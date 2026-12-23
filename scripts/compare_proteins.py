#!/usr/bin/env python3
"""One figure comparing finished runs of several proteins.

    python scripts/compare_proteins.py RUNDIR:CONFIG [RUNDIR:CONFIG ...] -o out.png

Each RUNDIR is a completed run (its results/site_rates.csv and
results/region_rates.csv), CONFIG the config it was run with.

A caution the figure states on its face: IQ-TREE normalises site rates within
each alignment, so a rate of 0.3 means "about a third of THIS protein's
average", not an absolute substitution rate. Rows are comparable for internal
contrast -- how sharply a protein separates its constrained parts from its fast
ones -- not for which protein evolves faster.
"""
from __future__ import annotations
import argparse, csv, json, sys
from pathlib import Path
import numpy as np
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                     "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "axes.titleweight": "normal",
                     "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
BLUE, PALE, GREY, RED = "#1F6FB2", "#9EC9E8", "#B8BCC2", "#B23A48"
ABBREV = [("Transactivation domain", "TAD"), ("C2HC pre-PHD-type", "pre-PHD"),
          ("C2H2-type ", "ZF"), ("PHD-type ", "PHD"), ("DNA_BIND", "DNA-bind"),
          ("Repressor domain", "Repressor"), ("linker ", "link "),
          ("Interaction with ", ""), ("A.T hook", "AT-hook"), ("; degenerate", "")]


def short(name, n=16):
    s = name.split(" (")[0]
    for a, b in ABBREV:
        s = s.replace(a, b)
    s = s.strip()
    return s if len(s) <= n else s[: n - 1] + "\u2026"


def rows(p):
    with open(p) as fh:
        return list(csv.DictReader(fh))


def is_folded(a, b, name, spans):
    """Part of a folded unit if it lies inside any of them, and is not one of
    the linkers the region partition inserts between units."""
    if spans and not isinstance(spans[0], (list, tuple)):
        spans = [spans]
    return (not name.startswith("linker")
            and any(lo <= a and b <= hi for lo, hi in spans))


def load(spec):
    rundir, cfgpath = spec.split(":", 1)
    rundir = Path(rundir)
    cfg = yaml.safe_load(open(cfgpath))
    blob = json.loads((rundir / "data" / "orthologs.json").read_text())
    span = [tuple(x) for x in (cfg.get("folded_spans") or blob.get("folded_spans")
                               or [blob["folded_span"]])]
    regions = [tuple(r) for r in
               json.loads((rundir / "data" / "regions.json").read_text())]
    n_taxa = len(blob["records"])
    return {"name": cfg["name"].upper(), "acc": cfg["reference"]["uniprot"],
            "span": span, "regions": regions, "n_taxa": n_taxa,
            "sites": rows(rundir / "results" / "site_rates.csv"),
            "regrates": rows(rundir / "results" / "region_rates.csv"),
            "minocc": cfg["qc"]["min_occupancy"]}


def draw_profile(ax, d, ytop=None):
    ok = [r for r in d["sites"]
          if r["site_rate"] and float(r["occupancy_frac"]) >= d["minocc"]]
    P = np.array([int(r["ref_pos"]) for r in ok])
    R = np.array([float(r["site_rate"]) for r in ok])
    by = {int(r["ref_pos"]): float(r["site_rate"]) for r in ok}
    sm = np.array([np.median([by[q] for q in range(p - 5, p + 6) if q in by]) for p in P])
    mean = R.mean()
    if ytop is None:
        ytop = max(2.0, float(np.ceil(np.percentile(R, 99) * 2) / 2))
    span_x = P.max() - P.min()
    ax.figure.canvas.draw()
    per_char = 6.5 * 0.60 * span_x / max(
        ax.get_window_extent().width / ax.figure.dpi * 72, 1)
    used = []
    for a, b, nme in d["regions"]:
        fold = is_folded(a, b, nme, d["span"])
        col = BLUE if fold else ("#F3F3F3" if nme.startswith("linker") else "#E8E8E8")
        ax.add_patch(Rectangle((a, 0), b - a, ytop, color=col, alpha=0.45, lw=0, zorder=0))
        if nme.startswith("linker"):
            continue
        lab, cx = short(nme), (a + b) / 2
        half = len(lab) * per_char / 2
        row = next((i for i, e in enumerate(used) if cx - half > e + 0.4 * per_char),
                   len(used))
        if row == len(used):
            used.append(-1e9)
        used[row] = cx + half
        ax.text(cx, ytop * (0.94 - 0.075 * row), lab, ha="center", va="bottom",
                fontsize=6.5, color=BLUE if fold else "#555555")
    inr = R <= ytop
    ax.scatter(P[inr], R[inr], s=2.0, color="#9A9A9A", alpha=0.5, lw=0, zorder=2)
    nout = int((~inr).sum())
    if nout:
        ax.scatter(P[~inr], np.full(nout, ytop * 0.985), s=9, marker="^",
                   facecolors="none", edgecolors="#6B6B6B", lw=0.6, zorder=4,
                   clip_on=False)
        # inside the axes, not the title: the title runs into the next
        # panel's letter on short proteins
        ax.text(0.995, 0.02, f"{nout} above axis", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=6.5, color="#6B6B6B")
    ax.plot(P, sm, lw=1.0, color="#222222", zorder=3)
    ax.axhline(mean, color=RED, lw=0.8, ls="--", zorder=3)
    ax.set_xlim(0, P.max() * 1.01); ax.set_ylim(0, ytop)
    ax.set_ylabel("site rate")
    ax.set_title(f"{d['name']}  ({d['acc']}, {len(d['sites'])} aa, {d['n_taxa']} taxa)"
                 f"   mean {mean:.2f}", loc="left")
    return mean


def draw_bars(ax, d, mean):
    rr = sorted(d["regrates"], key=lambda r: -float(r["mean_rate"]))
    v = [float(r["mean_rate"]) for r in rr]
    cols = [BLUE if is_folded(int(r["start"]), int(r["end"]), r["region"], d["span"])
            else GREY for r in rr]
    ax.barh(range(len(rr)), v, color=cols, height=0.68, zorder=3)
    ax.axvline(mean, color=RED, lw=0.8, ls="--", zorder=4)
    ax.set_yticks(range(len(rr)))
    ax.set_yticklabels([short(r["region"]) for r in rr], fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("mean site rate")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runs", nargs="+", help="RUNDIR:CONFIG")
    ap.add_argument("-o", "--out", default="protein_comparison.png")
    a = ap.parse_args()
    data = [load(s) for s in a.runs]
    n = len(data)
    fig = plt.figure(figsize=(7.2, 2.5 * n + 0.6))
    gs = fig.add_gridspec(n, 2, width_ratios=[2.35, 1], wspace=0.40, hspace=0.78)
    for i, d in enumerate(data):
        axp = fig.add_subplot(gs[i, 0]); axb = fig.add_subplot(gs[i, 1])
        mean = draw_profile(axp, d)
        draw_bars(axb, d, mean)
        if i == n - 1:
            axp.set_xlabel("residue in the human reference")
        for ax, L in ((axp, "abc"[i] + "1"), (axb, "abc"[i] + "2")):
            ax.text(-0.10 if L.endswith("1") else -0.34, 1.06, L,
                    transform=ax.transAxes, fontweight="bold", fontsize=9)
    fig.text(0.5, 0.005,
             "Blue = folded core. Rates are normalised within each alignment, so "
             "0.3 means a third of that protein's own\nmean (dashed line); the y "
             "scale differs per row. Compare each region against its own dashed "
             "line,\nnot one protein's absolute rate against another's.",
             ha="center", va="bottom", fontsize=6.5, color="#6B6B6B")
    fig.savefig(a.out)
    print("wrote", a.out)
    for d in data:
        print(f"  {d['name']:6s} {len(d['sites']):5d} positions, "
              f"{len(d['regions']):2d} regions, folded core {d['span']}")


if __name__ == "__main__":
    main()
