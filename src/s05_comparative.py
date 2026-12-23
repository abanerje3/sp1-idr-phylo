"""Fit Brownian motion, Ornstein-Uhlenbeck and white noise to IDR composition.

Every IDR is fitted separately, plus one pooled fit over all of them. A protein
is not one folded block with disorder in front: PHF14 has long linkers between
its PHD fingers, and most of MeCP2's disorder lies after its MBD. Both were
invisible when the IDR was defined as "everything before the folded core".

The scaffold tree is NOT ultrametric, so alpha and the phylogenetic half-life
are per substitution, not per unit time. See NOTES.md.
Writes results/model_comparison.csv and results/traits.csv, both carrying an
`idr` column.
"""
from __future__ import annotations
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import csv, json, re
import numpy as np
import dendropy
from scipy.optimize import minimize_scalar
from scipy.linalg import cho_factor, cho_solve
from common import load_config, read_fasta, DATA, RESULTS, argparser
import uniprot

TRAIT_FN = {
    "pct_Q":    lambda s: s.count("Q") / len(s) * 100,
    "pct_ST":   lambda s: (s.count("S") + s.count("T")) / len(s) * 100,
    "pct_G":    lambda s: s.count("G") / len(s) * 100,
    "pct_P":    lambda s: s.count("P") / len(s) * 100,
    "pct_arom": lambda s: sum(s.count(c) for c in "FWY") / len(s) * 100,
    "fcr":      lambda s: sum(s.count(c) for c in "DEKR") / len(s) * 100,
    "ncpr":     lambda s: (s.count("E") + s.count("D") - s.count("K") - s.count("R")) / len(s) * 100,
}


def covariance(tree_path: str, outgroup: str):
    """BM covariance and root-to-tip depths, rooting by splitting the outgroup edge."""
    t = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    og = next(l for l in t.leaf_node_iter() if l.taxon.label == outgroup)
    L = og.edge.length or 0.0
    t.reroot_at_edge(og.edge, length1=L / 2, length2=L / 2, update_bipartitions=True)
    t.is_rooted = True
    tips = sorted(l.taxon.label for l in t.leaf_node_iter())
    idx = {s: i for i, s in enumerate(tips)}
    depth = {}
    for nd in t.preorder_node_iter():
        depth[nd] = 0.0 if nd.parent_node is None else depth[nd.parent_node] + (nd.edge.length or 0.0)
    lv = {l.taxon.label: l for l in t.leaf_node_iter()}
    C = np.zeros((len(tips), len(tips)))
    for a in tips:
        pa = set(lv[a].ancestor_iter(inclusive=True))
        for b in tips:
            C[idx[a], idx[b]] = depth[next(x for x in lv[b].ancestor_iter(inclusive=True) if x in pa)]
    return tips, C, np.diag(C).copy()


def gls_logL(V: np.ndarray, x: np.ndarray) -> float:
    cf = cho_factor(V + np.eye(len(x)) * 1e-10, lower=True)
    o = np.ones(len(x))
    z0 = (o @ cho_solve(cf, x)) / (o @ cho_solve(cf, o))
    r = x - z0
    s2 = (r @ cho_solve(cf, r)) / len(x)
    return -0.5 * (len(x) * np.log(2 * np.pi * s2) + 2 * np.sum(np.log(np.diag(cf[0]))) + len(x))


def ref_to_col(aligned: str) -> dict[int, int]:
    """reference residue number -> 0-based alignment column."""
    out, n = {}, 0
    for i, c in enumerate(aligned):
        if c != "-":
            n += 1
            out[n] = i
    return out


def fit_all(traits, tips, C, h, cfg, idr_name, writer):
    """BM / OU / white for every trait of one IDR. Returns rows written."""
    H = np.add.outer(h, h) - 2 * C
    ou = lambda a: np.exp(-a * H) * (1 - np.exp(-2 * a * C)) / (2 * a)
    n = len(tips)
    for tr in cfg["traits"]:
        x = np.array([traits[s][tr] for s in tips])
        lb, lw = gls_logL(C, x), gls_logL(np.diag(h), x)
        r = minimize_scalar(lambda la: -gls_logL(ou(np.exp(la)), x),
                            bounds=(np.log(1e-3), np.log(1e4)), method="bounded")
        a = float(np.exp(r.x)); lo = gls_logL(ou(a), x)
        # see s08: a bound hit is a degenerate search, not a fitted alpha
        bound = "upper" if a > 9e3 else "lower" if a < 1.1e-3 else ""
        A = {"BM": 4 - 2 * lb + 12 / (n - 3), "OU": 6 - 2 * lo + 24 / (n - 4),
             "white": 4 - 2 * lw + 12 / (n - 3)}
        best = min(A, key=A.get) if not bound else f"degenerate ({bound} bound)"
        writer.writerow([idr_name, tr, round(lb, 3), round(lo, 3), round(lw, 3),
                         round(A["OU"] - A["BM"], 3), round(a, 4),
                         round(float(np.log(2) / a), 5), best])
        print(f"  {tr:10s} {lb:8.2f} {lo:8.2f} {lw:8.2f} {A['OU']-A['BM']:+8.2f}  {best}")


def main() -> None:
    cfg = load_config(argparser(__doc__).parse_args().config)
    blob = json.loads((DATA / "orthologs.json").read_text())
    recs, ref_sp = blob["records"], blob["reference"]
    outgroup = cfg["outgroup"]
    min_len = int(cfg.get("qc", {}).get("min_idr_len", 30))

    folded = [tuple(x) for x in (cfg.get("folded_spans")
                                 or blob.get("folded_spans")
                                 or [blob["folded_span"]])]
    ref_len = len(recs[ref_sp]["seq"])
    idrs = uniprot.idr_spans(ref_len, folded, min_len)
    if not idrs:
        raise SystemExit(f"no IDR of at least {min_len} aa outside the folded units "
                         f"{folded}; lower qc.min_idr_len or check folded_spans")

    tips, C, h = covariance(RESULTS / "scaffold_tree.nwk", outgroup)
    print(f"{len(tips)} tips; root-to-tip {h.min():.3f} to {h.max():.3f} "
          f"({h.max()/h.min():.1f}x -- tree is not ultrametric)")
    print(f"folded units: {', '.join(f'{a}-{b}' for a, b in folded)}")

    # Each IDR is located once on the reference; every ortholog's boundary is
    # whatever aligns to it. No per-sequence domain detection, so nothing here
    # assumes a domain family.
    aln = read_fasta(DATA / "full.aln.fa")
    colmap = ref_to_col(aln[ref_sp])

    per_idr, usable = {}, []
    for a, b, name in idrs:
        if a not in colmap or b not in colmap:
            print(f"  {name}: reference bounds missing from the alignment, skipped")
            continue
        ca, cb = colmap[a], colmap[b]
        seqs = {sp: aln[sp][ca:cb + 1].replace("-", "") for sp in tips}
        ref_n = len(seqs[ref_sp])
        thin = [sp for sp, q in seqs.items() if len(q) < 0.30 * ref_n]
        if thin:
            print(f"  {name}: {len(thin)} taxa cover under 30% of it "
                  f"({', '.join(thin[:4])}{'...' if len(thin) > 4 else ''})")
        if len(thin) > len(tips) / 4:
            print(f"  {name}: skipped -- too many taxa barely cover it")
            continue
        per_idr[name] = {sp: {k: fn(q) for k, fn in TRAIT_FN.items()}
                         for sp, q in seqs.items() if len(q) >= 5}
        if len(per_idr[name]) < len(tips):
            print(f"  {name}: skipped -- {len(tips)-len(per_idr[name])} taxa have "
                  f"almost nothing there")
            del per_idr[name]
            continue
        for sp in tips:
            per_idr[name][sp]["idr_len"] = len(seqs[sp])
        usable.append((a, b, name))
        print(f"  {name}: {b-a+1} aa in the reference, "
              f"{min(len(q) for q in seqs.values())}-{max(len(q) for q in seqs.values())} aa across taxa")

    if not usable:
        raise SystemExit("no IDR survived coverage checks")

    # Pooled: every IDR concatenated, in order along the protein.
    pooled = {}
    for sp in tips:
        q = "".join(aln[sp][colmap[a]:colmap[b] + 1].replace("-", "")
                    for a, b, _ in usable)
        pooled[sp] = {k: fn(q) for k, fn in TRAIT_FN.items()}
        pooled[sp]["idr_len"] = len(q)
    per_idr["all IDRs pooled"] = pooled

    order = [n for _, _, n in usable] + ["all IDRs pooled"]
    with open(RESULTS / "traits.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["idr", "species"] + list(TRAIT_FN) + ["idr_len"])
        w.writeheader()
        for name in order:
            for sp in tips:
                w.writerow({"idr": name, "species": sp,
                            **{k: round(v, 4) for k, v in per_idr[name][sp].items()}})

    with open(RESULTS / "model_comparison.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["idr", "trait", "logL_BM", "logL_OU", "logL_white",
                    "dAICc_OU_minus_BM", "alpha_per_substitution",
                    "half_life_subs_per_site", "best_model"])
        for name in order:
            print(f"\n{name}   ({min(per_idr[name][s]['idr_len'] for s in tips)}"
                  f"-{max(per_idr[name][s]['idr_len'] for s in tips)} aa across taxa)")
            print(f"  {'trait':10s} {'BM':>8s} {'OU':>8s} {'white':>8s} {'dAICc':>8s}  best")
            fit_all(per_idr[name], tips, C, h, cfg, name, w)
    print(f"\nwrote results/model_comparison.csv and results/traits.csv "
          f"({len(order)} IDR blocks x {len(cfg['traits'])} traits)")


if __name__ == "__main__":
    main()
