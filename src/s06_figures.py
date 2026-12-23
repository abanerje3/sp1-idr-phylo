"""Figures: rate profile along the reference, region summary, phosphosites.

Writes results/region_conservation.png (three panels) and results/model_fits.png.

Nothing here is specific to one protein. Which regions count as the folded core
is taken from the folded span s01 resolved, not guessed from region names or
sizes, so it is right for C2H2 fingers, PHD fingers or anything else.
"""
from __future__ import annotations
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import csv, json, re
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
ABBREV = [("Transactivation domain", "TAD"), ("C2HC pre-PHD-type", "pre-PHD"),
          ("C2H2-type ", "ZF"), ("PHD-type ", "PHD"), ("DNA_BIND", "DNA-bind"),
          ("Repressor domain", "Repressor"), ("linker ", "link "),
          ("Interaction with ", ""), ("A.T hook", "AT-hook")]


def short(name: str, n: int = 18) -> str:
    """UniProt region names are long; keep axis and band labels readable."""
    s = name.split(" (")[0]
    for a, b in ABBREV:
        s = s.replace(a, b)
    s = s.strip()
    return s if len(s) <= n else s[: n - 1] + "\u2026"


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def regions_of(cfg):
    p = DATA / "regions.json"
    if p.exists():
        return [tuple(r) for r in json.loads(p.read_text())]
    if cfg.get("regions"):
        return [tuple(r) for r in cfg["regions"]]
    raise SystemExit("No region partition: run s04_site_rates.py first.")


def folded_spans(cfg):
    """Every folded unit, as s01 resolved them."""
    if cfg.get("folded_spans"):
        return [tuple(x) for x in cfg["folded_spans"]]
    p = DATA / "orthologs.json"
    if p.exists():
        b = json.loads(p.read_text())
        if b.get("folded_spans"):
            return [tuple(x) for x in b["folded_spans"]]
        if b.get("folded_span"):
            return [tuple(b["folded_span"])]
    if cfg.get("folded_span"):
        return [tuple(cfg["folded_span"])]
    raise SystemExit("No folded units: run s01_orthologs.py first, or set "
                     "`folded_spans` in the config.")


def is_folded(a, b, name, spans):
    """Part of a folded unit if it lies inside any of them, and is not one of
    the linkers the region partition inserts between units."""
    if spans and not isinstance(spans[0], (list, tuple)):
        spans = [spans]
    return (not name.startswith("linker")
            and any(lo <= a and b <= hi for lo, hi in spans))


def slowest_window(by_pos, lo, hi, width):
    """The lowest mean-rate window of `width` residues inside [lo, hi]."""
    best = None
    for s in range(lo, hi - width + 2):
        vals = [by_pos[p] for p in range(s, s + width) if p in by_pos]
        if len(vals) < 0.8 * width:
            continue
        m = float(np.mean(vals))
        if best is None or m < best[0]:
            best = (m, s, s + width - 1)
    return best


def profile(cfg, ax, span):
    sr = rows(RESULTS / "site_rates.csv")
    minocc = cfg["qc"]["min_occupancy"]
    ok = [r for r in sr if r["site_rate"] and float(r["occupancy_frac"]) >= minocc]
    P = np.array([int(r["ref_pos"]) for r in ok])
    R = np.array([float(r["site_rate"]) for r in ok])
    by = {int(r["ref_pos"]): float(r["site_rate"]) for r in ok}
    sm = np.array([np.median([by[q] for q in range(p - 5, p + 6) if q in by]) for p in P])
    mean = R.mean()
    ytop = float(np.percentile(R, 99.0))
    ytop = max(2.0, np.ceil(ytop * 2) / 2)

    span_x = P.max() - P.min()
    # data units per character, from the axes width in points
    ax.figure.canvas.draw()
    ax_pts = ax.get_window_extent().width / ax.figure.dpi * 72
    per_char = 7 * 0.60 * span_x / max(ax_pts, 1)
    rows_used = []          # right edge of the last label on each row
    for a, b, nme in regions_of(cfg):
        if nme.startswith("linker"):
            # Linkers get a band but no label: "83-145" on its own says
            # nothing, and they are the ones that crowd the row.
            ax.add_patch(Rectangle((a, 0), b - a, ytop, color="#F3F3F3",
                                   alpha=0.45, lw=0, zorder=0))
            continue
        fold = is_folded(a, b, nme, span)
        lab = short(nme)
        cx = (a + b) / 2
        half = len(lab) * per_char / 2
        row = next((i for i, edge in enumerate(rows_used)
                    if cx - half > edge + 0.4 * per_char), len(rows_used))
        if row == len(rows_used):
            rows_used.append(-1e9)
        rows_used[row] = cx + half
        col = BLUE if fold else ("#F3F3F3" if nme.startswith("linker") else "#E8E8E8")
        ax.add_patch(Rectangle((a, 0), b - a, ytop, color=col, alpha=0.45, lw=0, zorder=0))
        ax.text(cx, ytop * (0.93 - 0.055 * row), lab,
                ha="center", va="bottom", fontsize=7,
                color=BLUE if fold else "#555555")

    inr = R <= ytop
    ax.scatter(P[inr], R[inr], s=2.5, color="#9A9A9A", alpha=0.55, lw=0, zorder=2)
    out = P[~inr]
    if len(out):
        ax.scatter(out, np.full(len(out), ytop * 0.985), s=11, marker="^",
                   facecolors="none", edgecolors="#6B6B6B", lw=0.6, zorder=4,
                   clip_on=False)
        ax.text(P.max() * 1.02, ytop * 0.985, f"{len(out)} site{'s'*(len(out)>1)}\nabove axis",
                color="#6B6B6B", fontsize=7, va="center", ha="left")
    ax.plot(P, sm, lw=1.1, color="#222222", zorder=3)
    ax.axhline(mean, color=RED, lw=0.8, ls="--", zorder=3)
    ax.text(P.max() * 1.02, mean, "protein\nmean", color=RED, fontsize=7,
            va="center", ha="left")

    # The conserved island: the slowest window of the disordered region. This
    # is the headline of the panel, so it is found from the data, not set here.
    w = int(cfg.get("figures", {}).get("idr_window", 25))
    note = None
    # Search every IDR, not just the one before the first folded unit, and
    # annotate the slowest window found anywhere in the disorder.
    import uniprot
    idrs = uniprot.idr_spans(len(sr), span,
                             int(cfg.get("qc", {}).get("min_idr_len", 30)))
    cands = [slowest_window(by, a, b, w) for a, b, _ in idrs if b - a + 1 >= w]
    cands = [c for c in cands if c]
    if cands:
        best = min(cands)
        if True:
            m, s0, s1 = best
            ax.add_patch(Rectangle((s0, 0), s1 - s0, ytop, color="#6A4C93",
                                   alpha=0.16, lw=0, zorder=1))
            ax.annotate(f"{s0}\u2013{s1}: slowest {w}-aa window of the IDR",
                        xy=(s0 + (s1 - s0) / 2, ytop * 0.30),
                        xytext=((s1 + P.max() * 0.98) / 2, ytop * 0.80),
                        color=RED, fontsize=7.5, ha="center", va="center",
                        arrowprops=dict(arrowstyle="->", color=RED, lw=0.9,
                                        connectionstyle="arc3,rad=0.25"),
                        zorder=6)
            note = (s0, s1, m)
    ax.set_xlim(0, P.max() * 1.02)
    ax.set_ylim(0, ytop)
    ax.set_xlabel(f"residue in human {cfg['name'].upper()} "
                  f"({cfg['reference']['uniprot']})")
    ax.set_ylabel("site rate")
    return mean, note


def phosphosites(ax, spans, pad=20):
    """Phosphosites in the folded units and their flanks, against those in the
    IDRs. Returns None when either group is too small to show."""
    sr = [r for r in rows(RESULTS / "site_rates.csv") if r["site_rate"]]
    near, idr = [], []
    for r in sr:
        if not re.search(r"MOD_RES:Phospho", r.get("uniprot_annotation", "") or ""):
            continue
        p, v = int(r["ref_pos"]), float(r["site_rate"])
        close = any(lo - pad <= p <= hi + pad for lo, hi in spans)
        (near if close else idr).append(v)
    if len(near) < 3 or len(idr) < 3:
        return None
    rng = np.random.default_rng(0)
    for i, (vals, col, lab) in enumerate(((near, BLUE, "in / beside\nthe core"),
                                          (idr, RED, "in the IDR"))):
        x = i + rng.uniform(-0.07, 0.07, len(vals))
        ax.scatter(x, vals, s=26, color=col, alpha=0.85, lw=0, zorder=3)
        ax.plot([i - 0.22, i + 0.22], [np.median(vals)] * 2, color="#222222",
                lw=1.8, zorder=4)
        ax.text(i, max(max(near), max(idr)) * 1.12, f"n={len(vals)}",
                ha="center", fontsize=7.5, color=col)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["in / beside\nthe core", "in the IDR"], fontsize=7.5)
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(0, max(max(near), max(idr)) * 1.28)
    ax.set_ylabel("site rate")
    ax.set_title("Annotated phosphosites")
    return float(np.median(near)), float(np.median(idr))


def main() -> None:
    cfg = load_config(argparser(__doc__).parse_args().config)
    span = folded_spans(cfg)

    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.78, wspace=0.46)
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])
    mean, note = profile(cfg, axA, span)
    axA.set_title("Per-residue evolutionary rate along the protein")

    rr = sorted(rows(RESULTS / "region_rates.csv"), key=lambda r: -float(r["mean_rate"]))
    v = [float(r["mean_rate"]) for r in rr]
    cols = []
    for r in rr:
        a, b, nme = int(r["start"]), int(r["end"]), r["region"]
        cols.append(BLUE if is_folded(a, b, nme, span)
                    else (PALE if note and a <= note[0] <= b else GREY))
    axB.barh(range(len(rr)), v, color=cols, height=0.66, zorder=3)
    axB.axvline(mean, color=RED, lw=0.8, ls="--", zorder=4)
    axB.set_yticks(range(len(rr)))
    axB.set_yticklabels([short(r["region"]) for r in rr], fontsize=7)
    axB.invert_yaxis()
    axB.set_xlabel("mean site rate")
    axB.set_title("Rate by region")

    ph = phosphosites(axC, span)
    if ph is None:
        axC.axis("off")
        axC.text(0.5, 0.5, "too few annotated\nphosphosites to compare",
                 ha="center", va="center", fontsize=8, color="#6B6B6B",
                 transform=axC.transAxes)

    for ax, L in ((axA, "a"), (axB, "b"), (axC, "c")):
        ax.text(-0.08 if L == "a" else -0.30, 1.05, L, transform=ax.transAxes,
                fontweight="bold", fontsize=10)
    out = RESULTS / "region_conservation.png"
    fig.savefig(out); plt.close(fig)
    print("wrote", out.relative_to(cfg["_repo"]))
    if note:
        print(f"  slowest IDR window: {note[0]}-{note[1]}, mean rate {note[2]:.3f}")
    if ph:
        print(f"  phosphosite median rate: core {ph[0]:.3f} vs IDR {ph[1]:.3f}")
    else:
        print("  phosphosite panel skipped (fewer than 3 sites in a group)")

    # Model fits get their own figure; the docstring used to promise this and
    # the stage never wrote it.
    mc = rows(RESULTS / "model_comparison.csv")
    mc.sort(key=lambda r: float(r["dAICc_OU_minus_BM"]))
    f2, ax = plt.subplots(figsize=(3.5, 2.6))
    d = [float(r["dAICc_OU_minus_BM"]) for r in mc]
    ax.barh(range(len(mc)), d, height=0.62, zorder=3,
            color=[BLUE if x < -2 else GREY for x in d])
    ax.axvline(0, color="#444444", lw=0.8)
    ax.axvline(-2, color=RED, lw=0.8, ls=":")
    ax.set_yticks(range(len(mc)))
    ax.set_yticklabels([r["trait"] for r in mc], fontsize=7)
    ax.set_xlabel("$\\Delta$AICc (OU $-$ BM)")
    ax.set_title("Constraint on IDR composition")
    out2 = RESULTS / "model_fits.png"
    f2.savefig(out2); plt.close(f2)
    print("wrote", out2.relative_to(cfg["_repo"]))


if __name__ == "__main__":
    main()
