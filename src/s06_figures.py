"""Figures: rate profile along the reference, and region / model summaries.

Writes results/region_conservation.png and results/model_fits.png.
"""
from __future__ import annotations
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import csv, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from common import load_config, DATA, RESULTS, argparser

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                     "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "axes.titleweight": "normal",
                     "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
BLUE, PALE, GREY, RED = "#1F6FB2", "#9EC9E8", "#B8BCC2", "#B23A48"


def short(name: str, n: int = 18) -> str:
    """UniProt region names are long; keep axis and band labels readable."""
    s = name.split(" (")[0].replace("Transactivation domain", "TAD")
    s = s.replace("C2H2-type", "ZF").replace("linker ", "")
    return s if len(s) <= n else s[: n - 1] + "\u2026"


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def regions_of(cfg):
    """The partition s04 resolved (config override or UniProt-derived)."""
    p = DATA / "regions.json"
    if p.exists():
        return [tuple(r) for r in json.loads(p.read_text())]
    if cfg.get("regions"):
        return [tuple(r) for r in cfg["regions"]]
    raise SystemExit("No region partition: run s04_site_rates.py first.")


def profile(cfg, ax):
    sr = rows(RESULTS / "site_rates.csv")
    ok = [r for r in sr if r["site_rate"] and float(r["occupancy_frac"]) >= cfg["qc"]["min_occupancy"]]
    P = np.array([int(r["ref_pos"]) for r in ok])
    R = np.array([float(r["site_rate"]) for r in ok])
    by = {int(r["ref_pos"]): float(r["site_rate"]) for r in ok}
    sm = np.array([np.median([by[q] for q in range(p - 5, p + 6) if q in by]) for p in P])
    ytop, mean = 4.0, R.mean()
    lastx, row = -1e9, 0
    for a, b, nme in regions_of(cfg):
        if b - a < 40 and nme.startswith("linker"):
            continue   # short linkers would crowd the band labels
        row = (row + 1) % 2 if (a + b) / 2 - lastx < 90 else 0
        lastx = (a + b) / 2
        folded = not nme.startswith("linker")
        col = BLUE if folded and b - a < 60 else ("#E8E8E8" if folded else "#F3F3F3")
        ax.add_patch(Rectangle((a, 0), b - a, ytop, color=col, alpha=0.45, lw=0, zorder=0))
        ax.text((a + b) / 2, ytop * (0.90 - 0.055 * row), short(nme),
                ha="center", va="bottom", fontsize=7,
                color=BLUE if col == BLUE else "#555555")
    inr = R <= ytop
    ax.scatter(P[inr], R[inr], s=2.5, color="#9A9A9A", alpha=0.55, lw=0, zorder=2)
    out = P[~inr]
    if len(out):
        ax.scatter(out, np.full(len(out), ytop * 0.985), s=11, marker="^", facecolors="none",
                   edgecolors="#6B6B6B", lw=0.6, zorder=4, clip_on=False)
        ax.text(P.max() * 1.02, ytop * 0.985, f"{len(out)} sites\nabove axis",
                color="#6B6B6B", fontsize=7, va="center", ha="left")
    ax.plot(P, sm, lw=1.1, color="#222222", zorder=3)
    ax.axhline(mean, color=RED, lw=0.8, ls="--", zorder=3)
    ax.text(P.max() * 1.02, mean, "protein\nmean", color=RED, fontsize=7, va="center", ha="left")
    ax.set_xlim(0, P.max() * 1.02); ax.set_ylim(0, ytop)
    ax.set_xlabel(f"residue in {cfg['reference']['uniprot']}"); ax.set_ylabel("site rate")
    ax.set_title("Per-residue evolutionary rate")
    return mean


def main() -> None:
    cfg = load_config(argparser(__doc__).parse_args().config)

    fig = plt.figure(figsize=(7.0, 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.70, wspace=0.46)
    axA = fig.add_subplot(gs[0, :]); axB = fig.add_subplot(gs[1, 0]); axC = fig.add_subplot(gs[1, 1])
    mean = profile(cfg, axA)

    rr = sorted(rows(RESULTS / "region_rates.csv"), key=lambda r: -float(r["mean_rate"]))
    v = [float(r["mean_rate"]) for r in rr]
    cols = [GREY if r["region"].startswith("linker") else
            (PALE if r["region"].startswith("Transactivation domain A") else BLUE) for r in rr]
    axB.barh(range(len(rr)), v, color=cols, height=0.66, zorder=3)
    axB.axvline(mean, color=RED, lw=0.8, ls="--", zorder=4)
    axB.set_yticks(range(len(rr)))
    axB.set_yticklabels([short(r["region"]) for r in rr], fontsize=7)
    axB.set_xlabel("mean site rate"); axB.set_title("Rate by region")

    mc = rows(RESULTS / "model_comparison.csv")
    mc.sort(key=lambda r: float(r["dAICc_OU_minus_BM"]))
    d = [float(r["dAICc_OU_minus_BM"]) for r in mc]
    axC.barh(range(len(mc)), d, height=0.62, zorder=3,
             color=[BLUE if x < -2 else GREY for x in d])
    axC.axvline(0, color="#444444", lw=0.8); axC.axvline(-2, color=RED, lw=0.8, ls=":")
    axC.set_yticks(range(len(mc))); axC.set_yticklabels([r["trait"] for r in mc], fontsize=7)
    axC.set_xlabel("$\\Delta$AICc (OU $-$ BM)")
    axC.set_title("Constraint on composition")

    for ax, L in ((axA, "a"), (axB, "b"), (axC, "c")):
        ax.text(-0.08, 1.04, L, transform=ax.transAxes, fontweight="bold", fontsize=10)
    out = RESULTS / "region_conservation.png"
    fig.savefig(out); plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
