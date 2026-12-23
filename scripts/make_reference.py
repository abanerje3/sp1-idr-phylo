#!/usr/bin/env python3
"""Freeze the current results/ as the reference that `make verify` checks against.

Run this only when you mean to move the reference -- after a deliberate change
you have inspected, not to make a failing verify go green.

    python scripts/make_reference.py --iqtree-version 3.1.4
"""
import argparse, csv, hashlib, json, shutil
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Tolerance reflects how each number is produced, not a uniform guess.
#   traits        pure arithmetic over sequences; bit-identical in practice,
#                 and verified so across Linux x86-64 and macOS arm64
#   rates         ML optimisation. Measured drift between Linux/IQ-TREE 3.1.4
#                 and macOS arm64/IQ-TREE 3.1.x: max 0.024 absolute, 0.32%
#                 relative, Spearman 0.999999, no region reordering. Tolerance
#                 is ~2x that, still far tighter than anything that could move
#                 a conclusion.
#   model_*       likelihood optima; alpha spans 0.07 to 88, so an absolute
#                 tolerance is crude -- 0.1 covers the 0.05 drift seen on the
#                 largest alpha without hiding a real model change, and
#                 best_model is compared exactly as a string anyway
#   peint_*       depends on torch build; the Flash variants autocast to
#                 bfloat16 and shift scores by ~0.1 nats/site vs fp32
FILES = {
    "traits.csv":                   {"key": ["species"],  "tol": 1e-6},
    "site_rates.csv":               {"key": ["ref_pos"],  "tol": 5e-2},
    "region_rates.csv":             {"key": ["region"],   "tol": 1e-2},
    "model_comparison.csv":         {"key": ["trait"],    "tol": 1e-1},
    "plddt_sites.csv":              {"key": ["ref_pos"],  "tol": 1e-2},
    "plddt_region_traits.csv":      {"key": ["species"],  "tol": 1e-3},
    "zf_contact_sites.csv":         {"key": ["ref_pos"],  "tol": 5e-2},
    "peint_site_scores.csv":        {"key": ["ref_pos"],  "tol": 5e-3},
    "peint_region_constraint.csv":  {"key": ["region"],   "tol": 5e-3},
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--iqtree-version", default=None)
    a = ap.parse_args()
    ref, res = ROOT / "reference", ROOT / "results"
    ref.mkdir(exist_ok=True)

    iqv = a.iqtree_version
    prov = res / "provenance.json"
    if iqv is None and prov.exists():
        iqv = json.loads(prov.read_text()).get("binaries", {}) \
                  .get("iqtree", {}).get("version")

    files, skipped = {}, []
    for name, spec in FILES.items():
        src = res / name
        if not src.exists():
            skipped.append(name)
            continue
        shutil.copy(src, ref / name)
        rows = list(csv.reader(open(src)))
        files[name] = {**spec,
                       "sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
                       "rows": len(rows) - 1,
                       "columns": len(rows[0])}

    man = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "iqtree_version": iqv,
        "note": "Frozen outputs for `make verify`. Regenerate only with "
                "scripts/make_reference.py after a change you have inspected.",
        "files": files,
    }
    (ref / "manifest.json").write_text(json.dumps(man, indent=2) + "\n")
    print(f"froze {len(files)} files into reference/ (IQ-TREE {iqv})")
    for n, f in files.items():
        print(f"  {n:30s} {f['rows']:4d} rows  tol {f['tol']:g}")
    if skipped:
        print(f"  skipped (not present): {', '.join(skipped)}")


if __name__ == "__main__":
    main()
