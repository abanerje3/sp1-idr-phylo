"""Fit Brownian motion, Ornstein-Uhlenbeck and white noise to IDR composition.

The scaffold tree is NOT ultrametric, so alpha and the phylogenetic half-life
are per substitution, not per unit time. See NOTES.md.
Writes results/model_comparison.csv and results/traits.csv.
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


def main() -> None:
    cfg = load_config(argparser(__doc__).parse_args().config)
    blob = json.loads((DATA / "orthologs.json").read_text())
    recs, folded_start = blob["records"], blob["folded_span"][0]
    ref_sp = blob["reference"]
    outgroup = cfg["outgroup"]

    tips, C, h = covariance(RESULTS / "scaffold_tree.nwk", outgroup)
    print(f"{len(tips)} tips; root-to-tip {h.min():.3f} to {h.max():.3f} "
          f"({h.max()/h.min():.1f}x -- tree is not ultrametric)")

    # One IDR definition, transferred through the alignment: the folded core is
    # located once on the reference, and each ortholog's boundary is whatever
    # aligns to it. No per-sequence domain detection, so nothing here assumes a
    # particular domain family.
    aln = read_fasta(DATA / "full.aln.fa")
    hu, col, n = aln[ref_sp], None, 0
    for i, c in enumerate(hu):
        if c != "-":
            n += 1
            if n == folded_start:
                col = i
                break
    if col is None:
        raise SystemExit(f"reference residue {folded_start} not found in the alignment")
    traits = {}
    for sp in tips:
        idr = aln[sp][:col].replace("-", "")
        if len(idr) < 50:
            raise SystemExit(f"{sp}: only {len(idr)} aa N-terminal to the folded core; "
                             f"check its annotation or exclude it")
        traits[sp] = {k: fn(idr) for k, fn in TRAIT_FN.items()}
        traits[sp]["idr_len"] = len(idr)
    print(f"IDR = residues before reference position {folded_start} "
          f"(alignment column {col + 1}); lengths "
          f"{min(t['idr_len'] for t in traits.values())}-"
          f"{max(t['idr_len'] for t in traits.values())} aa")

    with open(RESULTS / "traits.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["species"] + list(TRAIT_FN) + ["idr_len"])
        w.writeheader()
        for sp in tips:
            w.writerow({"species": sp, **{k: round(v, 4) for k, v in traits[sp].items()}})

    H = np.add.outer(h, h) - 2 * C
    ou = lambda a: np.exp(-a * H) * (1 - np.exp(-2 * a * C)) / (2 * a)
    n = len(tips)
    with open(RESULTS / "model_comparison.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["trait", "logL_BM", "logL_OU", "logL_white", "dAICc_OU_minus_BM",
                    "alpha_per_substitution", "half_life_subs_per_site", "best_model"])
        print(f"\n{'trait':10s} {'BM':>8s} {'OU':>8s} {'white':>8s} {'dAICc':>8s}  best")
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
            w.writerow([tr, round(lb, 3), round(lo, 3), round(lw, 3),
                        round(A["OU"] - A["BM"], 3), round(a, 4),
                        round(float(np.log(2) / a), 5), best])
            print(f"{tr:10s} {lb:8.2f} {lo:8.2f} {lw:8.2f} {A['OU']-A['BM']:+8.2f}  {best}")
    print("\nwrote results/model_comparison.csv and results/traits.csv")


if __name__ == "__main__":
    main()
