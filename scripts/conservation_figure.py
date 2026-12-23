#!/usr/bin/env python3
"""Cross-species conservation: identity along the protein, plus the alignment
block of its most conserved disordered window.

    python scripts/conservation_figure.py RUNDIR:CONFIG [...] -o out.png

For each protein: a profile of how many species carry the human residue, and
the residue-level alignment of the slowest window of its IDR -- the same window
s06 annotates, so the two figures agree.

Identity is a different measurement from the s06 site rate. Rate is a fitted
quantity that accounts for the tree, so two substitutions on one long branch
cost less than two on separate short ones; identity just counts species. They
usually agree and are worth reading together when they do not.
"""
from __future__ import annotations
import argparse, csv, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "axes.titleweight": "normal",
                     "savefig.dpi": 300, "savefig.bbox": "tight", "pdf.fonttype": 42})
BLUE, PALE, GREY, RED = "#1F6FB2", "#C9E2F5", "#B8BCC2", "#B23A48"
ABBREV = [("Transactivation domain", "TAD"), ("C2HC pre-PHD-type", "pre-PHD"),
          ("C2H2-type ", "ZF"), ("PHD-type ", "PHD"), ("Repressor domain", "Repressor"),
          ("Interaction with ", ""), ("A.T hook", "AT-hook"), ("; degenerate", "")]


def short(name, n=16):
    s = name.split(" (")[0]
    for a, b in ABBREV:
        s = s.replace(a, b)
    s = s.strip()
    return s if len(s) <= n else s[: n - 1] + "\u2026"


def pretty(sp):
    p = sp.split("_")
    return p[0].capitalize() + " " + " ".join(p[1:])


def read_fasta(p):
    seqs, name = {}, None
    for line in Path(p).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def is_folded(a, b, name, spans):
    """Part of a folded unit if it lies inside any of them, and is not one of
    the linkers the region partition inserts between units."""
    if spans and not isinstance(spans[0], (list, tuple)):
        spans = [spans]
    return (not name.startswith("linker")
            and any(lo <= a and b <= hi for lo, hi in spans))


def slowest_window(by, lo, hi, w):
    best = None
    for s in range(lo, hi - w + 2):
        v = [by[p] for p in range(s, s + w) if p in by]
        if len(v) < 0.8 * w:
            continue
        m = float(np.mean(v))
        if best is None or m < best[0]:
            best = (m, s, s + w - 1)
    return best


def load(spec):
    rundir, cfgpath = spec.split(":", 1)
    rundir = Path(rundir)
    cfg = yaml.safe_load(open(cfgpath))
    blob = json.loads((rundir / "data" / "orthologs.json").read_text())
    span = [tuple(x) for x in (cfg.get("folded_spans") or blob.get("folded_spans")
                               or [blob["folded_span"]])]
    with open(rundir / "results" / "site_rates.csv") as fh:
        sites = list(csv.DictReader(fh))
    order = ["homo_sapiens"] + [t for t in cfg["taxa"]
                                if t not in cfg.get("exclude", {}) or {}]
    aln = read_fasta(rundir / "data" / "full.aln.fa")
    order = [s for s in order if s in aln]
    return {"name": cfg["name"].upper(), "acc": cfg["reference"]["uniprot"],
            "span": span, "sites": sites, "aln": aln, "order": order,
            "window": int(cfg.get("figures", {}).get("idr_window", 25)),
            "regions": [tuple(r) for r in
                        json.loads((rundir / "data" / "regions.json").read_text())],
            "cols": {int(s["human_pos"] if "human_pos" in s else s["ref_pos"]):
                     int(s["aln_col"]) for s in
                     json.loads((rundir / "data" / "sites.json").read_text())}}


def draw_identity(ax, d):
    ok = [r for r in d["sites"] if r["identity_frac"]]
    P = np.array([int(r["ref_pos"]) for r in ok])
    I = np.array([100 * float(r["identity_frac"]) for r in ok])
    by = {int(r["ref_pos"]): float(r["site_rate"]) for r in d["sites"] if r["site_rate"]}
    sm = np.array([np.mean([I[j] for j in range(max(0, i - 5), min(len(I), i + 6))])
                   for i in range(len(I))])
    span_x = P.max() - P.min()
    ax.figure.canvas.draw()
    per_char = 6.5 * 0.60 * span_x / max(
        ax.get_window_extent().width / ax.figure.dpi * 72, 1)
    used = []
    for a, b, nme in d["regions"]:
        fold = is_folded(a, b, nme, d["span"])
        col = BLUE if fold else ("#F5F5F5" if nme.startswith("linker") else "#EAEAEA")
        ax.add_patch(Rectangle((a, 0), b - a, 100, color=col, alpha=0.40, lw=0, zorder=0))
        if nme.startswith("linker"):
            continue
        lab, cx = short(nme), (a + b) / 2
        half = len(lab) * per_char / 2
        row = next((i for i, e in enumerate(used) if cx - half > e + 0.4 * per_char),
                   len(used))
        if row == len(used):
            used.append(-1e9)
        used[row] = cx + half
        ax.text(cx, 101 - 7 * row, lab, ha="center", va="bottom", fontsize=6.5,
                color=BLUE if fold else "#555555")
    # Search every IDR, not just the stretch before the first folded unit.
    import uniprot
    idrs = uniprot.idr_spans(int(P.max()), d["span"], d.get("min_idr_len", 30))
    cands = [w for w in (slowest_window(by, a, b, d["window"])
                         for a, b, _ in idrs if b - a + 1 >= d["window"]) if w]
    win = min(cands) if cands else None
    if win:
        _, lo, hi = win
        ax.add_patch(Rectangle((lo, 0), hi - lo, 100, color=RED, alpha=0.18,
                               lw=0, zorder=1))
        # keep the label inside the axes: a window at the N-terminus would
        # otherwise be centred near x=0 and clipped
        lx = min(max((lo + hi) / 2, 0.045 * P.max()), 0.955 * P.max())
        ax.text(lx, 103, f"{lo}\u2013{hi}", ha="center", va="bottom",
                fontsize=7, color=RED)
    ax.scatter(P, I, s=1.8, color="#9A9A9A", alpha=0.45, lw=0, zorder=2)
    ax.plot(P, sm, lw=1.1, color="#222222", zorder=3)
    ax.set_xlim(0, P.max() * 1.01); ax.set_ylim(0, 112)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("% identical\nto human", fontsize=8)
    ax.set_title(f"{d['name']}  ({d['acc']}, {len(d['order'])} species)", loc="left")
    return win


def draw_block(ax, d, win):
    ax.axis("off")
    if not win:
        ax.text(0.5, 0.5, "no IDR long enough for a window", ha="center",
                va="center", fontsize=8, color="#6B6B6B", transform=ax.transAxes)
        return
    _, lo, hi = win
    pos = [p for p in range(lo, hi + 1) if p in d["cols"]]
    cols = [d["cols"][p] - 1 for p in pos]
    letters = {s: [d["aln"][s][c] if c < len(d["aln"][s]) else "-" for c in cols]
               for s in d["order"]}
    human = letters["homo_sapiens"]
    allsame = [all(letters[s][j] == human[j] for s in d["order"])
               for j in range(len(pos))]
    n, m = len(d["order"]), len(pos)
    for j in range(m):
        if allsame[j]:
            ax.add_patch(Rectangle((j - 0.5, -0.5), 1, n, color=PALE, lw=0, zorder=0))
    for i, s in enumerate(d["order"]):
        ax.text(-0.9, i, pretty(s), ha="right", va="center", fontsize=6.2,
                style="italic")
        for j in range(m):
            ch = letters[s][j]
            ax.text(j, i, ch, ha="center", va="center", fontsize=7.0, family="monospace",
                    color="#222222" if ch == human[j] else RED, zorder=2)
    for j in range(0, m, 5):
        ax.text(j, -1.2, str(pos[j]), ha="center", va="bottom", fontsize=6,
                color="#6B6B6B")
    ax.set_xlim(-11, m - 0.5); ax.set_ylim(n - 0.5, -2.0)
    ax.set_title(f"    residues {lo}\u2013{hi}: the most conserved window of the IDR",
                 loc="left", fontsize=8)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runs", nargs="+")
    ap.add_argument("-o", "--out", default="conservation.png")
    a = ap.parse_args()
    data = [load(s) for s in a.runs]
    n = len(data)
    heights = []
    for d in data:
        heights += [1.15, 0.115 * len(d["order"]) + 0.40]
    GAP = 0.80                                   # inches between panels
    total = sum(heights) + GAP * (2 * n - 1) + 0.9
    fig = plt.figure(figsize=(7.2, total))
    gs = fig.add_gridspec(2 * n, 1, height_ratios=heights,
                          hspace=GAP / (sum(heights) / (2 * n)))
    for i, d in enumerate(data):
        axp = fig.add_subplot(gs[2 * i]); axb = fig.add_subplot(gs[2 * i + 1])
        win = draw_identity(axp, d)
        draw_block(axb, d, win)
        axp.set_xlabel(f"residue in human {d['name']}")
        axp.text(-0.09, 1.22, "abc"[i], transform=axp.transAxes,
                 fontweight="bold", fontsize=10)
    fig.text(0.5, 0.004,
             "Blue columns: identical in every species shown.  Red letters: differ "
             "from human.  Blue bands: folded core.\nIdentity counts species; the "
             "s06 site rate fits the tree. They answer slightly different questions.",
             ha="center", va="bottom", fontsize=6.5, color="#6B6B6B")
    fig.savefig(a.out)
    print("wrote", a.out)
    for d in data:
        print(f"  {d['name']:6s} {len(d['order'])} species")


if __name__ == "__main__":
    main()
