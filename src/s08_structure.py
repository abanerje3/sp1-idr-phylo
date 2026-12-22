"""Has the order/disorder architecture itself evolved?

s04 asks how fast each residue changed and s05 whether the IDR's composition is
under constraint. Neither asks the structural question, and for Sp1 the usual
structural question does not apply: 87% of the reference model sits below pLDDT
50, so there is no fold to superpose. Comparing ortholog models by RMSD would
produce a confident number about coordinates that are not a structure.

What can be compared is the *profile* of predicted order. AlphaFold's pLDDT is a
well-behaved per-residue order signal even where the coordinates are not usable,
so each ortholog gives an order profile along the protein, and the profile can be
treated as a continuous trait on the tree exactly as composition is in s05. The
question becomes: is a region that is ordered in human also ordered in zebrafish,
and does the pattern drift or stay put?

Two things are reported for every region, and the difference between them is the
point:

    mean_plddt  the raw value, which is NOT safe to compare across species
    mean_z      pLDDT standardised within each ortholog, which is

pLDDT reflects how much homologous sequence AlphaFold had as well as how ordered
the residue is, so a poorly sampled genome scores low for reasons that are not
biology. Across this ortholog set the global pLDDT runs 35.2 to 44.0 with no
clear relation to taxonomy, which is the shape that confound would take.
Standardising within each ortholog makes every species its own control and asks
only about the shape of its profile -- the same correction s07 needed for the
same kind of reason.

Writes results/plddt_sites.csv, results/plddt_region_traits.csv and
results/plddt_model_comparison.csv.
"""
from __future__ import annotations
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import csv, json
import numpy as np
from scipy.optimize import minimize_scalar
from common import load_config, get, read_fasta, DATA, RESULTS, argparser
from fetchers import make_fetcher
from s05_comparative import covariance, gls_logL

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def parse_cif(path: pathlib.Path) -> tuple[str, dict[int, float]]:
    """(sequence, {residue number: pLDDT}) from a model's CA atoms.

    AlphaFold writes pLDDT into the B-factor column, so the CA of each residue
    carries that residue's confidence.
    """
    seq, plddt = {}, {}
    for ln in path.read_text().splitlines():
        if not ln.startswith("ATOM"):
            continue
        f = ln.split()
        if f[3] != "CA":
            continue
        n = int(f[8])
        seq[n] = THREE_TO_ONE.get(f[5], "X")
        plddt[n] = float(f[14])
    order = sorted(seq)
    return "".join(seq[i] for i in order), plddt


def accessions(recs: dict, fetch, cache: pathlib.Path) -> dict[str, str]:
    """UniProt accession per taxon, cached: an Ensembl protein ID has none."""
    known = json.loads(cache.read_text()) if cache.exists() else {}
    changed = False
    for sp, r in sorted(recs.items()):
        if sp in known:
            continue
        known[sp] = (r["protein_id"] if r["source"] == "uniprot"
                     else fetch.uniprot_xref(r["protein_id"]))
        changed = True
        print(f"  {sp:26s} {known[sp]}")
    if changed:
        cache.write_text(json.dumps(known, indent=1, sort_keys=True))
    return {k: v for k, v in known.items() if v}


def pruned_tree(src: pathlib.Path, keep: set[str], dest: pathlib.Path) -> pathlib.Path:
    import dendropy
    t = dendropy.Tree.get(path=str(src), schema="newick", preserve_underscores=True)
    t.retain_taxa_with_labels(list(keep))
    dest.write_text(t.as_string(schema="newick", suppress_rooting=True,
                                unquoted_underscores=True))
    return dest


def fit_models(tips, C, h, trait: np.ndarray):
    """BM vs OU vs white, by the same AICc comparison s05 uses."""
    H = np.add.outer(h, h) - 2 * C
    ou = lambda a: np.exp(-a * H) * (1 - np.exp(-2 * a * C)) / (2 * a)
    n = len(tips)
    lb, lw = gls_logL(C, trait), gls_logL(np.diag(h), trait)
    r = minimize_scalar(lambda la: -gls_logL(ou(np.exp(la)), trait),
                        bounds=(np.log(1e-3), np.log(1e4)), method="bounded")
    a = float(np.exp(r.x))
    lo = gls_logL(ou(a), trait)
    A = {"BM": 4 - 2 * lb + 12 / (n - 3), "OU": 6 - 2 * lo + 24 / (n - 4),
         "white": 4 - 2 * lw + 12 / (n - 3)}
    # alpha at a bound is not a fitted value. At the top OU has degenerated into
    # white noise, at the bottom into Brownian motion, and in both cases the
    # "winner" is an artefact of the search range rather than a comparison.
    at_bound = "upper" if a > 9e3 else "lower" if a < 1.1e-3 else ""
    return lb, lo, lw, a, A, min(A, key=A.get), at_bound


def main() -> None:
    ap = argparser(__doc__)
    ap.add_argument("--fetcher", default="http", choices=("http", "skill", "auto"))
    a = ap.parse_args()
    cfg = load_config(a.config)
    blob = json.loads((DATA / "orthologs.json").read_text())
    recs, ref_sp = blob["records"], blob["reference"]
    aln = read_fasta(DATA / "full.aln.fa")
    sites = json.loads((DATA / "sites.json").read_text())
    regions = [tuple(r) for r in json.loads((DATA / "regions.json").read_text())]
    c2r = {s["aln_col"]: s["human_pos"] for s in sites}

    fetch = make_fetcher(a.fetcher, get, cfg.get("ensembl_host"))
    print(f"resolving UniProt accessions (via {fetch.name})")
    acc = accessions(recs, fetch, DATA / "uniprot_accessions.json")
    print(f"{len(acc)}/{len(recs)} taxa have one")

    # Fetch, then check. A model is built from its UniProt sequence, which need
    # not be the ortholog sequence this pipeline aligned: if they differ, every
    # residue index is wrong and the profile would be silently misplaced.
    profiles, dropped = {}, {}
    for sp, ac in sorted(acc.items()):
        dest = DATA / "alphafold" / f"{ac}.cif"
        if not dest.exists():
            try:
                if fetch.alphafold_cif(ac, dest) is None:
                    dropped[sp] = "no AlphaFold model"
                    continue
            except Exception as e:
                dropped[sp] = f"{type(e).__name__}"
                continue
        model_seq, plddt = parse_cif(dest)
        if model_seq != recs[sp]["seq"]:
            dropped[sp] = (f"model sequence differs from the ortholog "
                           f"({len(model_seq)} vs {len(recs[sp]['seq'])} aa)")
            continue
        profiles[sp] = plddt
    print(f"\n{len(profiles)} usable models; {len(dropped)} dropped")
    for sp, why in sorted(dropped.items()):
        print(f"  {sp:26s} {why}")
    if len(profiles) < 10:
        raise SystemExit("too few models for a comparative fit")

    # Project onto reference coordinates, then standardise within each ortholog.
    per_sp: dict[str, dict[int, float]] = {}
    for sp, plddt in profiles.items():
        cols = [i + 1 for i, c in enumerate(aln[sp]) if c != "-"]
        vals = {}
        for j, col in enumerate(cols, start=1):
            rp = c2r.get(col)
            if rp is not None and j in plddt:
                vals[rp] = plddt[j]
        per_sp[sp] = vals
    n_proj = {sp: len(v) for sp, v in per_sp.items()}
    print(f"projected onto the reference: {min(n_proj.values())}-{max(n_proj.values())} "
          f"positions per taxon")

    zed = {}
    for sp, v in per_sp.items():
        arr = np.array(list(v.values()), float)
        mu, sd = arr.mean(), arr.std(ddof=1)
        zed[sp] = {p: (x - mu) / sd for p, x in v.items()} if sd else {}
        print(f"  {sp:26s} mean pLDDT {mu:5.1f}  sd {sd:5.1f}")

    with open(RESULTS / "plddt_sites.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ref_pos", "aa", "region", "n_taxa", "mean_plddt", "sd_plddt",
                    "mean_z", "site_rate"])
        by_pos = {s["human_pos"]: s for s in sites}
        region_of = {s["human_pos"]: next((n for lo, hi, n in regions
                                           if lo <= s["human_pos"] <= hi), "")
                     for s in sites}
        for rp in sorted(by_pos):
            raw = [per_sp[sp][rp] for sp in per_sp if rp in per_sp[sp]]
            zs = [zed[sp][rp] for sp in zed if rp in zed[sp]]
            if not raw:
                continue
            s = by_pos[rp]
            w.writerow([rp, s["aa"], region_of[rp], len(raw),
                        round(float(np.mean(raw)), 2),
                        round(float(np.std(raw, ddof=1)), 2) if len(raw) > 1 else "",
                        round(float(np.mean(zs)), 4) if zs else "",
                        "" if s["rate"] != s["rate"] else round(s["rate"], 4)])

    tree = pruned_tree(RESULTS / "scaffold_tree.nwk", set(profiles),
                       DATA / "structure_tree.nwk")
    tips, C, h = covariance(tree, cfg["outgroup"])
    print(f"\n{len(tips)} tips on the pruned tree; root-to-tip "
          f"{h.min():.3f} to {h.max():.3f}")

    traits = {}
    for lo, hi, name in regions:
        traits[name] = {
            sp: (float(np.mean([zed[sp][p] for p in zed[sp] if lo <= p <= hi]))
                 if any(lo <= p <= hi for p in zed[sp]) else np.nan)
            for sp in tips}
    with open(RESULTS / "plddt_region_traits.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["species"] + [n for _, _, n in regions])
        for sp in tips:
            w.writerow([sp] + [round(traits[n][sp], 4) if traits[n][sp] == traits[n][sp]
                               else "" for _, _, n in regions])

    print(f"\n{'region':42s} {'BM':>8s} {'OU':>8s} {'white':>8s} {'dAICc':>8s}  best")
    rows, n_degenerate = [], 0
    for lo, hi, name in regions:
        x = np.array([traits[name][sp] for sp in tips])
        if not np.all(np.isfinite(x)) or x.std() == 0:
            print(f"{name:42s} {'--- not scored in every taxon ---':>36s}")
            continue
        lb, lo_, lw, alpha, A, best, at_bound = fit_models(tips, C, h, x)
        if at_bound:
            best = f"degenerate (alpha at {at_bound} bound)"
            n_degenerate += 1
        rows.append([name, round(lb, 3), round(lo_, 3), round(lw, 3),
                     round(A["OU"] - A["BM"], 3), round(alpha, 4), best,
                     round(float(x.std(ddof=1)), 4)])
        print(f"{name:42s} {lb:8.2f} {lo_:8.2f} {lw:8.2f} "
              f"{A['OU']-A['BM']:+8.2f}  {best}")
    with open(RESULTS / "plddt_model_comparison.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["region", "logL_BM", "logL_OU", "logL_white",
                    "dAICc_OU_minus_BM", "alpha_per_substitution", "best_model",
                    "between_species_sd"])
        w.writerows(rows)
    if n_degenerate:
        print(f"\n{n_degenerate}/{len(rows)} regions hit an optimiser bound. The "
              f"between-species variation in this trait is far smaller than the\n"
              f"differences between regions, so there is little tree-structured "
              f"signal to fit and the model comparison is not informative.")
    print("\nwrote results/plddt_sites.csv, plddt_region_traits.csv, "
          "plddt_model_comparison.csv")


if __name__ == "__main__":
    main()
