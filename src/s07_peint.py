"""Constraint beyond a generic model of protein evolution, from PEINT.

The rate model in s04 says how fast a site changed; it cannot say whether that is
slow *for a protein of this kind over this much evolutionary time*. PEINT is an
autoregressive model of p(descendant | ancestor, t) trained on ~15,000 families,
so for an ortholog pair it gives both the surprise of the real descendant and its
own expected surprise. The difference is the part the generic model misses.

For every ordered pair of taxa (x -> y) at patristic distance t, one teacher-forced
pass gives a distribution over each residue of y. Per position:

    nll_i    = -log p(y_i | y_<i, x, t)      surprise of the residue that is there
    H_i      = -sum_a p(a) log p(a)          the model's own expected surprise
    excess_i = H_i - nll_i

excess is zero in expectation if y really were drawn from the model, positive
where the actual residue is more predictable than the model's own uncertainty
(conserved beyond expectation) and negative where it is less.

Raw excess cannot be averaged across pairs of different divergence. Measured on
this ortholog set, the correlation between per-site excess and the s04 rate runs
from +0.30 at near-identity (human/chimp, t~0) to -0.29 at t=0.83
(human/elephant shark): where the sequences are nearly the same, nll collapses to
zero and excess degenerates into H, which tracks variability rather than
constraint. H and -nll are each stably signed over the whole range (+0.30 to
+0.59 and -0.30 to -0.64); it is their difference that moves with t.

That confound is strictly between pairs, while the question -- which regions are
constrained -- is between regions. So the region table standardises excess across
regions *within* each pair before averaging over pairs, which removes the per-pair
divergence effect without modelling it. Both quantities are reported: `mean_z` is
the standardised statistic the ranking uses, `mean_excess` the raw nats.

Two conventions are taken from PEINT's own peint/evaluation/_likelihood.py so the
numbers are comparable with that code: the distribution is renormalised over the
20 amino acids, and the final target (EOS) is dropped. Residues that carry no mass
under that restriction (X and friends) are left unscored rather than -inf.

PeintTransformerVanilla is used rather than a Flash variant, and not only because it
runs on CPU: the Flash path autocasts to bfloat16, which the upstream README puts at
about 0.1 nats per site, and this statistic is a difference of two quantities in nats.

Writes results/peint_site_scores.csv, results/peint_region_constraint.csv and
results/peint_pair_scores.csv.
"""
from __future__ import annotations
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import csv, json, math, time
import numpy as np
from common import load_config, read_fasta, DATA, RESULTS, argparser

# PEINT's own emittable set; see peint/models/_transformer.py
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


# --------------------------------------------------------------------------
# pairs and times
# --------------------------------------------------------------------------

def pair_times(tree_path, taxa: list[str]) -> dict[tuple[str, str], float]:
    """Patristic distance between every pair of taxa, in expected substitutions
    per site -- the unit PEINT's t is normalised to, so it is passed through as is."""
    import dendropy
    t = dendropy.Tree.get(path=str(tree_path), schema="newick",
                          preserve_underscores=True)
    pdm = dendropy.PhylogeneticDistanceMatrix.from_tree(t)
    label = {l.taxon.label: l.taxon for l in t.leaf_node_iter()}
    missing = [s for s in taxa if s not in label]
    if missing:
        sys.exit(f"not in {tree_path.name}: {', '.join(missing)}")
    out = {}
    for i, a in enumerate(taxa):
        for b in taxa[i + 1:]:
            out[(a, b)] = float(pdm.distance(label[a], label[b]))
    return out


# --------------------------------------------------------------------------
# coordinate projection
# --------------------------------------------------------------------------

def residue_to_column(aligned: str) -> list[int]:
    """1-based alignment column of each ungapped residue, in order."""
    return [i + 1 for i, c in enumerate(aligned) if c != "-"]


def column_to_refpos(sites: list[dict]) -> dict[int, int]:
    """Alignment column -> reference position, for columns the reference occupies."""
    return {s["aln_col"]: s["human_pos"] for s in sites}


# --------------------------------------------------------------------------
# scoring
# --------------------------------------------------------------------------

def score_direction(model, vocab, x_seq: str, y_seq: str, t: float, device,
                    non_aa_tokens):
    """Per-residue (nll, entropy) for y given x at time t. Arrays are len(y_seq),
    NaN where the residue carries no mass over the 20 amino acids."""
    import torch
    import torch.nn.functional as F

    x_enc, _ = model.encode_sequences([x_seq])
    y_enc, y_tgt = model.encode_sequences([y_seq], targets=True)
    x_enc, y_enc, y_tgt = x_enc.to(device), y_enc.to(device), y_tgt.to(device)
    x_mask = x_enc.eq(vocab.padding_idx)
    y_mask = y_enc.eq(vocab.padding_idx)
    ts = torch.tensor([[t]], dtype=torch.float32, device=device)

    logits = model.evaluate_transition_logits(x_enc, y_enc, ts, x_mask, y_mask).float()
    logits[:, :, non_aa_tokens] = -torch.inf

    logp = F.log_softmax(logits, dim=-1)                     # [1, L, V]
    p = logp.exp()
    H = -(torch.where(torch.isfinite(logp), p * logp,
                      torch.zeros_like(logp))).sum(-1)       # [1, L]
    nll = -logp.gather(-1, y_tgt.clamp(min=0).unsqueeze(-1)).squeeze(-1)  # [1, L]

    keep = y_tgt.ne(vocab.padding_idx)
    nll = nll[keep].detach().cpu().numpy()[:-1]              # drop EOS
    H = H[keep].detach().cpu().numpy()[:-1]
    bad = ~np.isfinite(nll)
    nll[bad] = np.nan
    H[bad] = np.nan
    assert len(nll) == len(y_seq), f"{len(nll)} scores for {len(y_seq)} residues"
    return nll, H


def build_model(checkpoint: str | None, device_name: str, random_weights: bool):
    import torch
    import _cherryml_stub
    if _cherryml_stub.install():
        print("  cherryml not installed; stubbed (see src/_cherryml_stub.py)")
    device = torch.device(device_name)
    if random_weights:
        from peint.models import PeintTransformerVanilla
        from peint.models._loading import _load_esm_model
        esm_model = _load_esm_model(use_flash=False)
        import esm as esm_pkg
        vocab = esm_pkg.data.Alphabet.from_architecture("ESM-1b")
        model = PeintTransformerVanilla(
            esm_model=esm_model, vocab=vocab,
            num_encoder_layers=5, num_decoder_layers=5,
            embed_dim=640, num_heads=20, dropout_p=0.0,
            use_attention_bias=True,
        ).to(device).eval()
        print("  random weights: numbers are meaningless, shapes are not")
        return model, vocab, device
    from peint.models import load_model
    model, vocab = load_model(checkpoint, use_cached_model=True,
                              device=device, use_flash=False)
    model.eval()
    # The docstring's fp32 claim depends on this being the Vanilla class, whose
    # evaluate_transition_logits does not autocast. load_model may fall back to it
    # from a Flash variant, so say which one actually came back.
    cls = type(model).__name__
    print(f"  model: {cls}" + ("" if cls == "PeintTransformerVanilla"
                               else "  -- NOT Vanilla: logits may be bfloat16"))
    return model, vocab, device


# --------------------------------------------------------------------------
# self-tests
# --------------------------------------------------------------------------

def selftest(model, vocab, device, non_aa_tokens, seqs, sites, aln, regions,
             times, t_min, t_max):
    """Three checks. Returns a dict of what each found; prints as it goes."""
    out = {}
    c2r = column_to_refpos(sites)
    rate = {s["human_pos"]: s["rate"] for s in sites}

    def dist(a, b):
        return times.get((a, b), times.get((b, a)))

    # [1] If PEINT's t is in substitutions per site, two things follow: copying the
    # ancestor is nearly free at t->0, and for a fixed pair the likelihood over t
    # peaks near the tree's own distance. Monotonicity is NOT expected -- the
    # sequences are fixed, so raising t only asks a worse question of the same data.
    print("\n[1] t semantics")
    nll_self, _ = score_direction(model, vocab, seqs["homo_sapiens"],
                                  seqs["homo_sapiens"], 1e-4, device, non_aa_tokens)
    out["self_nll_at_t0"] = float(np.nanmean(nll_self))
    print(f"    p(y=x | x, t->0): mean nll {out['self_nll_at_t0']:.4f} "
          f"(near 0 if t is substitutions per site)")

    grid = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
    out["argmin"] = {}
    for b in ("mus_musculus", "gallus_gallus", "danio_rerio"):
        true_t = dist("homo_sapiens", b)
        nlls = [float(np.nanmean(score_direction(model, vocab, seqs["homo_sapiens"],
                                                 seqs[b], t, device, non_aa_tokens)[0]))
                for t in grid]
        best, spread = grid[int(np.argmin(nlls))], max(nlls) - min(nlls)
        out["argmin"][b] = {"tree_t": true_t, "argmin_t": best, "nll_spread": spread}
        print(f"    {b:16s} tree t={true_t:6.3f}  argmin t={best:5.2f}  "
              f"nll spread over the grid {spread:.4f} nats")
    print("    (the surface is flat in t, so t is weakly identified; the result "
          "should not be sensitive to it)")

    # [2] Projection. Use a pair the analysis actually keeps, at its own distance:
    # scoring an excluded pair at a fabricated t tests nothing the run will do.
    cand = [(p, t) for p, t in times.items() if t_min <= t <= t_max
            and "homo_sapiens" in p]
    (a, b), t = max(cand, key=lambda kv: kv[1])
    y_sp = b if a == "homo_sapiens" else a
    print(f"\n[2] coordinate projection: homo_sapiens -> {y_sp} at its own t={t:.3f}")
    nll, H = score_direction(model, vocab, seqs["homo_sapiens"], seqs[y_sp], t,
                             device, non_aa_tokens)
    cols = residue_to_column(aln[y_sp])
    e_, h_, n_, r_ = [], [], [], []
    for j, col in enumerate(cols):
        rp = c2r.get(col)
        if rp is None or not np.isfinite(H[j] - nll[j]):
            continue
        rr = rate.get(rp)
        if rr is None or not np.isfinite(rr):
            continue
        e_.append(H[j] - nll[j]); h_.append(H[j]); n_.append(-nll[j]); r_.append(rr)
    e_, h_, n_, r_ = map(np.array, (e_, h_, n_, r_))
    out["n_projected"] = len(e_)
    out["rho_excess_vs_rate"] = _spearman(e_, r_)
    out["rho_H_vs_rate"] = _spearman(h_, r_)
    out["rho_negnll_vs_rate"] = _spearman(n_, r_)
    print(f"    {len(e_)} positions projected")
    print(f"    rho(excess, rate) = {out['rho_excess_vs_rate']:+.3f}  (negative expected "
          f"inside the window)")
    print(f"    rho(H, rate)      = {out['rho_H_vs_rate']:+.3f}  (positive: entropy "
          f"tracks variability)")
    print(f"    rho(-nll, rate)   = {out['rho_negnll_vs_rate']:+.3f}  (negative: accuracy "
          f"tracks conservation)")
    if out["rho_excess_vs_rate"] > 0:
        print("    WARNING: positive. Either the projection is wrong or this pair is "
              "too close for excess to separate from H.")
    return out


def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 3:
        return float("nan")
    ra, rb = _rank(a), _rank(b)
    ra, rb = ra - ra.mean(), rb - rb.mean()
    d = math.sqrt(float((ra ** 2).sum()) * float((rb ** 2).sum()))
    return float((ra * rb).sum() / d) if d else float("nan")


def _rank(v: np.ndarray) -> np.ndarray:
    order = np.argsort(v, kind="mergesort")
    r = np.empty(len(v), float)
    r[order] = np.arange(len(v), dtype=float)
    # average ties
    sv = v[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        if j > i:
            r[order[i:j + 1]] = r[order[i:j + 1]].mean()
        i = j + 1
    return r


def shuffle_control(region_of: dict[int, str], pos_excess: dict[int, float],
                    n: int = 2000, seed: int = 0) -> tuple[float, float, float]:
    """Permutation test on how much of the per-site excess variance region
    identity explains. Returns (eta2, permuted 95th percentile, p).

    The statistic is eta-squared, not the spread of the region means: with 13
    regions running from 5 to 235 sites, a spread is dominated by whichever
    small region happens to be noisiest, which makes the test answer a question
    about region size rather than about region identity.
    """
    rng = np.random.default_rng(seed)
    pos = [p for p in pos_excess if region_of.get(p)]
    vals = np.array([pos_excess[p] for p in pos])
    labs = np.array([region_of[p] for p in pos])

    def eta2(values: np.ndarray, labels: np.ndarray) -> float:
        gm = values.mean()
        tot = float(((values - gm) ** 2).sum())
        if not tot:
            return float("nan")
        btw = sum(len(values[labels == u]) * (values[labels == u].mean() - gm) ** 2
                  for u in np.unique(labels))
        return float(btw / tot)

    obs = eta2(vals, labs)
    null = np.array([eta2(vals, rng.permutation(labs)) for _ in range(n)])
    return obs, float(np.percentile(null, 95)), float((null >= obs).mean())


# --------------------------------------------------------------------------

def main() -> None:
    ap = argparser(__doc__)
    ap.add_argument("--checkpoint", default=None,
                    help="model_checkpoints/peint.ckpt from the PEINT release")
    ap.add_argument("--device", default="cpu", help="cpu, mps or cuda")
    ap.add_argument("--random-weights", action="store_true",
                    help="untrained model: validates shapes, not biology")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--max-pairs", type=int, default=None)
    ap.add_argument("--resume", action="store_true",
                    help="continue from data/peint_scores.jsonl instead of rescoring")
    ap.add_argument("--t-min", type=float, default=None)
    ap.add_argument("--t-max", type=float, default=None)
    a = ap.parse_args()
    cfg = load_config(a.config)
    pk = cfg.get("peint") or {}
    t_min = a.t_min if a.t_min is not None else pk.get("t_min", 0.05)
    t_max = a.t_max if a.t_max is not None else pk.get("t_max", 2.5)
    ckpt = a.checkpoint or pk.get("checkpoint")
    if not ckpt and not a.random_weights:
        sys.exit("need --checkpoint (or peint.checkpoint in the config), "
                 "or --random-weights for a shape-only run")

    orth = json.loads((DATA / "orthologs.json").read_text())
    seqs = {sp: r["seq"] for sp, r in orth["records"].items()}
    aln = read_fasta(DATA / "full.aln.fa")
    sites = json.loads((DATA / "sites.json").read_text())
    regions = [tuple(r) for r in json.loads((DATA / "regions.json").read_text())]
    excl = cfg.get("exclude") or {}
    taxa = sorted(sp for sp in seqs if sp in aln and sp not in excl)
    print(f"{len(taxa)} taxa, {len(sites)} reference positions, "
          f"{len(regions)} regions")

    times = pair_times(RESULTS / "scaffold_tree.nwk", taxa)
    inwin = {k: v for k, v in times.items() if t_min <= v <= t_max}
    print(f"{len(times)} pairs; {len(inwin)} with {t_min} <= t <= {t_max} "
          f"(t range {min(times.values()):.2e} to {max(times.values()):.3f})")

    import torch
    model, vocab, device = build_model(ckpt, a.device, a.random_weights)
    non_aa = torch.tensor([vocab.get_idx(tok) for tok in vocab.all_toks
                           if tok not in AMINO_ACIDS], device=device)

    if a.selftest:
        res = selftest(model, vocab, device, non_aa, seqs, sites, aln, regions,
                       times, t_min, t_max)
        print("\nselftest:", json.dumps(res, indent=2, default=float))
        return

    c2r = column_to_refpos(sites)
    region_of = {}
    for s in sites:
        region_of[s["human_pos"]] = next(
            (n for lo, hi, n in regions if lo <= s["human_pos"] <= hi), None)

    # Accumulate per reference position. Each direction's per-site scores are
    # appended to a resumable log first: 440 forward passes is ~25 min on two
    # cores, and a machine that sleeps mid-run should not cost the whole thing.
    acc: dict[int, list[tuple[float, float]]] = {}
    pair_rows = []
    pairs = sorted(inwin.items(), key=lambda kv: kv[1])
    if a.max_pairs:
        pairs = pairs[:a.max_pairs]

    log = DATA / "peint_scores.jsonl"
    done: set[tuple[str, str]] = set()
    if a.resume and log.exists():
        for ln in log.read_text().splitlines():
            try:
                rec = json.loads(ln)
            except ValueError:
                continue            # a line cut short by the interruption
            done.add((rec["x"], rec["y"]))
            for rp_s, e in rec["excess"].items():
                acc.setdefault(int(rp_s), []).append((e, rec["t"]))
            for r, (n_, m) in rec["regions"].items():
                pair_rows.append([rec["x"], rec["y"], rec["t"], r, n_, m])
        print(f"resuming: {len(done)} directions already in {log.name}")
    fh_log = open(log, "a" if a.resume else "w")

    t0, scored = time.time(), 0
    for n, ((sa, sb), t) in enumerate(pairs, 1):
        for x_sp, y_sp in ((sa, sb), (sb, sa)):
            if (x_sp, y_sp) in done:
                continue
            nll, H = score_direction(model, vocab, seqs[x_sp], seqs[y_sp], t,
                                     device, non_aa)
            cols = residue_to_column(aln[y_sp])
            by_region: dict[str, list[float]] = {}
            per_pos: dict[int, float] = {}
            per_nll: dict[int, float] = {}
            per_H: dict[int, float] = {}
            for j, col in enumerate(cols):
                rp = c2r.get(col)
                if rp is None:
                    continue
                e = H[j] - nll[j]
                if not np.isfinite(e):
                    continue
                e = round(float(e), 5)
                acc.setdefault(rp, []).append((e, t))
                per_pos[rp] = e
                # nll and H are logged separately, not just their difference:
                # excess turned out not to separate constraint from how familiar
                # the model is with the region, and testing a replacement should
                # not cost another 25 minutes of forward passes.
                per_nll[rp] = round(float(nll[j]), 5)
                per_H[rp] = round(float(H[j]), 5)
                r = region_of.get(rp)
                if r:
                    by_region.setdefault(r, []).append(e)
            by_r = {r: [len(v), round(float(np.mean(v)), 5)]
                    for r, v in by_region.items()}
            for r, (n_, m) in by_r.items():
                pair_rows.append([x_sp, y_sp, round(t, 6), r, n_, m])
            fh_log.write(json.dumps({"x": x_sp, "y": y_sp, "t": round(t, 6),
                                     "excess": per_pos, "nll": per_nll,
                                     "H": per_H, "regions": by_r}) + "\n")
            fh_log.flush()
            scored += 1
        el = time.time() - t0
        per = el / max(scored, 1)
        left = sum(1 for (p, _) in pairs[n:] for d in (0, 1)) - 0
        print(f"  [{n}/{len(pairs)}] {sa} <-> {sb}  t={t:.4f}  "
              f"{per:.1f}s/pass  eta {per * left / 60:.1f}min", flush=True)
    fh_log.close()

    with open(RESULTS / "peint_site_scores.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ref_pos", "aa", "region", "mean_excess", "sd_excess",
                    "n_pairs", "site_rate"])
        by_pos = {s["human_pos"]: s for s in sites}
        for rp in sorted(acc):
            v = np.array([e for e, _ in acc[rp]])
            s = by_pos[rp]
            w.writerow([rp, s["aa"], region_of.get(rp) or "",
                        round(float(v.mean()), 5),
                        round(float(v.std(ddof=1)), 5) if len(v) > 1 else "",
                        len(v),
                        "" if s["rate"] != s["rate"] else round(s["rate"], 4)])

    with open(RESULTS / "peint_pair_scores.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ancestor", "descendant", "t", "region", "n_sites",
                    "mean_excess"])
        w.writerows(pair_rows)

    pos_excess = {rp: float(np.mean([e for e, _ in v])) for rp, v in acc.items()}
    eta2_obs, eta2_p95, p_shuffle = shuffle_control(region_of, pos_excess)

    rate_rank = {}
    with open(RESULTS / "region_rates.csv") as fh:
        for i, row in enumerate(csv.DictReader(fh)):
            rate_rank[row["region"]] = i + 1

    # Standardise across regions within each pair, then average over pairs. Raw
    # excess carries the pair's divergence, which is a nuisance here; z-scoring
    # inside a pair removes it without modelling it. See the module docstring.
    per_pair: dict[tuple[str, str], dict[str, float]] = {}
    for x_sp, y_sp, t, r, n, m in pair_rows:
        per_pair.setdefault((x_sp, y_sp), {})[r] = m
    z_by_region: dict[str, list[float]] = {}
    for (x_sp, y_sp), by_r in per_pair.items():
        v = np.array(list(by_r.values()))
        sd = v.std(ddof=1)
        if len(v) < 3 or not np.isfinite(sd) or sd == 0:
            continue
        mu = v.mean()
        for r, m in by_r.items():
            z_by_region.setdefault(r, []).append((m - mu) / sd)
    print(f"\nstandardised within {len(per_pair)} scored directions")

    # Resample taxa, not directions. The 440 directions are 24 taxa in all
    # pairings on one tree, so they are nowhere near independent: bootstrapping
    # them directly treats n=440 when the effective n is closer to 24, and
    # returns intervals far too tight to believe.
    z_by_pair = {}
    for (x_sp, y_sp), by_r in per_pair.items():
        v = np.array(list(by_r.values()))
        sd = v.std(ddof=1)
        if len(v) < 3 or not np.isfinite(sd) or sd == 0:
            continue
        mu = v.mean()
        z_by_pair[(x_sp, y_sp)] = {r: (m - mu) / sd for r, m in by_r.items()}

    rng = np.random.default_rng(0)
    taxa_arr = np.array(taxa)
    boot_means: dict[str, list[float]] = {}
    for _ in range(2000):
        pick = set(rng.choice(taxa_arr, len(taxa_arr), replace=True))
        acc_b: dict[str, list[float]] = {}
        for (x_sp, y_sp), by_r in z_by_pair.items():
            if x_sp not in pick or y_sp not in pick:
                continue
            for r, z in by_r.items():
                acc_b.setdefault(r, []).append(z)
        for r, v in acc_b.items():
            boot_means.setdefault(r, []).append(float(np.mean(v)))

    rows = []
    for lo, hi, name in regions:
        z = np.array(z_by_region.get(name, []))
        raw = np.array([pos_excess[p] for p in pos_excess if lo <= p <= hi])
        if not len(z) or not len(raw):
            continue
        boot = np.array(boot_means.get(name, [np.nan]))
        rows.append([name, lo, hi, len(raw), len(z),
                     round(float(z.mean()), 4),
                     round(float(np.nanpercentile(boot, 2.5)), 4),
                     round(float(np.nanpercentile(boot, 97.5)), 4),
                     round(float(raw.mean()), 5),
                     rate_rank.get(name, "")])
    rows.sort(key=lambda r: -r[5])
    with open(RESULTS / "peint_region_constraint.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["region", "start", "end", "n_sites", "n_pairs", "mean_z",
                    "ci_lo", "ci_hi", "mean_excess_nats", "iqtree_rate_rank"])
        w.writerows(rows)

    print(f"\n{'region':40s} {'n':>5s} {'mean_z':>7s}  {'95% CI':>16s} "
          f"{'nats':>8s}  rate_rank")
    for r in rows:
        print(f"{r[0]:40s} {r[3]:5d} {r[5]:7.3f}  [{r[6]:6.3f},{r[7]:6.3f}] "
              f"{r[8]:8.4f}  {r[9]}")
    peint_rank = {r[0]: i + 1 for i, r in enumerate(rows)}
    both = [(peint_rank[r[0]], r[9]) for r in rows if r[9] != ""]
    if len(both) > 2:
        rho = _spearman(np.array([p for p, _ in both], float),
                        np.array([q for _, q in both], float))
        print(f"\nPEINT rank vs IQ-TREE rate rank: Spearman rho = {rho:+.3f} "
              f"over {len(both)} regions")
    print(f"\nregion identity explains {100 * eta2_obs:.1f}% of per-site excess "
          f"variance (eta^2 = {eta2_obs:.4f}; permuted 95th pct {eta2_p95:.4f}; "
          f"p = {p_shuffle:.4g})")
    if p_shuffle >= 0.05:
        print("  NOT significant: the per-region differences above are within what "
              "random region labels produce on these same positions. Read the table "
              "as descriptive only.")
    print("wrote results/peint_site_scores.csv, peint_region_constraint.csv, "
          "peint_pair_scores.csv")


if __name__ == "__main__":
    main()
