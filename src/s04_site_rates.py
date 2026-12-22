"""Per-site evolutionary rates, mapped to reference coordinates and regions.

Writes results/site_rates.csv and results/region_rates.csv.
"""
from __future__ import annotations
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import csv, json, re
import numpy as np
from common import load_config, run, need, get, read_fasta, write_fasta, DATA, RESULTS, argparser
import uniprot
from fetchers import make_fetcher

UNI = "https://rest.uniprot.org/uniprotkb"


def main() -> None:
    ap = argparser(__doc__)
    ap.add_argument("--fetcher", default="http", choices=("http", "skill", "auto"),
                    help="only used if data/<accession>.txt is missing; s01 caches it")
    a = ap.parse_args()
    cfg = load_config(a.config)
    need("iqtree")
    ref_sp, acc = cfg["reference"]["species"], cfg["reference"]["uniprot"]
    min_occ = cfg["qc"]["min_occupancy"]

    aln = read_fasta(DATA / "full.aln.fa")
    taxa = [t for t in aln if t not in (cfg.get("exclude") or {})]
    write_fasta(DATA / "rates_input.fa", {t: aln[t] for t in taxa})

    run(["iqtree", "-s", str(DATA / "rates_input.fa"), "-te", str(DATA / "species.tre"),
         "-m", cfg["models"]["rates"], "--rate", "--prefix", str(DATA / "rates"),
         "--quiet", "-redo", "-T", "2",
         "-seed", str(cfg.get("iqtree_seed", 12345))])

    rate = {}
    for ln in (DATA / "rates.rate").read_text().splitlines():
        if ln.startswith("#") or ln.startswith("Site"):
            continue
        p = ln.split()
        if len(p) >= 2:
            try:
                rate[int(p[0])] = float(p[1])
            except ValueError:
                pass

    # s01 caches this; the fetcher is only needed if data/ was cleared
    txt = uniprot.entry_text(acc, DATA,
                             make_fetcher(a.fetcher, get, cfg.get("ensembl_host")).uniprot_txt
                             if not (DATA / f"{acc}.txt").exists()
                             else (lambda _a: ""))
    feats = uniprot.features(txt)
    if cfg.get("regions"):
        regions = [(a, b, n) for a, b, n in cfg["regions"]]
        print(f"regions: {len(regions)} blocks from config")
    else:
        regions = [(a, b, n) for a, b, n in
                   uniprot.region_partition(feats, uniprot.sequence_length(txt))]
        print(f"regions: {len(regions)} blocks derived from UniProt {acc}")
    region_of = lambda p: next((n for a, b, n in regions if a <= p <= b), "?")
    # resolved partition, so later stages do not re-derive it
    (DATA / "regions.json").write_text(json.dumps([list(r) for r in regions], indent=1))
    ann: dict[int, list[str]] = {}
    for f in feats:
        if f["key"] in ("MOD_RES", "MOTIF", "SITE", "CROSSLNK", "ZN_FING"):
            for p in range(f["start"], f["end"] + 1):
                ann.setdefault(p, []).append(
                    f"{f['key']}:{f['note'][:40]}" if f["note"] else f["key"])

    hu = aln[ref_sp]
    sites, pos = [], 0
    for i, c in enumerate(hu):
        if c == "-":
            continue
        pos += 1
        col = [aln[t][i] for t in taxa]
        occ = sum(1 for x in col if x != "-")
        sites.append({"human_pos": pos, "aa": c, "aln_col": i + 1,
                      "region": region_of(pos), "rate": rate.get(i + 1, float("nan")),
                      "identity": (sum(1 for x in col if x == c) / occ) if occ else 0.0,
                      "occupancy": occ / len(taxa)})

    with open(RESULTS / "site_rates.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ref_pos", "aa", "region", "site_rate", "identity_frac",
                    "occupancy_frac", "invariant", "uniprot_annotation"])
        for s in sites:
            w.writerow([s["human_pos"], s["aa"], s["region"],
                        "" if s["rate"] != s["rate"] else round(s["rate"], 4),
                        round(s["identity"], 4), round(s["occupancy"], 3),
                        int(s["occupancy"] >= min_occ and s["identity"] == 1.0),
                        "; ".join(ann.get(s["human_pos"], []))])

    ok = [s for s in sites if s["occupancy"] >= min_occ and s["rate"] == s["rate"]]
    print(f"\n{'region':22s} {'n':>5s} {'rate':>7s} {'%ident':>8s} {'%invar':>8s}")
    with open(RESULTS / "region_rates.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["region", "start", "end", "n_sites", "mean_rate", "median_rate",
                    "mean_identity_pct", "pct_invariant"])
        rows = []
        for a, b, nme in regions:
            s = [x for x in ok if a <= x["human_pos"] <= b]
            if not s:
                continue
            r = np.array([x["rate"] for x in s]); idt = np.array([x["identity"] for x in s])
            rows.append([nme, a, b, len(s), round(r.mean(), 4), round(float(np.median(r)), 4),
                         round(idt.mean() * 100, 2), round(float(np.mean(idt == 1.0) * 100), 2)])
        for row in sorted(rows, key=lambda x: x[4]):
            w.writerow(row)
            print(f"{row[0]:22s} {row[3]:5d} {row[4]:7.3f} {row[6]:7.1f}% {row[7]:7.1f}%")
    print(f"\nprotein mean rate {np.mean([x['rate'] for x in ok]):.3f}")
    (DATA / "sites.json").write_text(json.dumps(sites))


if __name__ == "__main__":
    main()
