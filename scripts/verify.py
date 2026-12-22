#!/usr/bin/env python3
"""Diff a fresh run against the committed reference outputs.

    python scripts/verify.py                 # all reference files
    python scripts/verify.py --tol 1e-3      # looser numeric tolerance

Reference files live in reference/ with a manifest that names each one's key
column and tolerance. Rates are optimised numerically, so exact equality is the
wrong test: the question is whether a number moved enough to change a
conclusion. Anything over tolerance is listed with the rows responsible, so a
failure says *what* changed rather than just that something did.

Exit status is 0 when everything is within tolerance, 1 otherwise, so this can
gate CI.
"""
import argparse, csv, hashlib, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REF, RES = ROOT / "reference", ROOT / "results"


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def as_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def compare(name, spec, tol_override):
    ref_p, res_p = REF / name, RES / name
    if not res_p.exists():
        return False, [f"missing from results/ -- has the stage been run?"], {}
    ref, res = read_csv(ref_p), read_csv(res_p)
    key = spec["key"]
    tol = tol_override if tol_override is not None else spec.get("tol", 1e-6)

    problems = []
    if set(ref[0]) != set(res[0]):
        only_ref = sorted(set(ref[0]) - set(res[0]))
        only_res = sorted(set(res[0]) - set(ref[0]))
        if only_ref:
            problems.append(f"columns gone: {', '.join(only_ref)}")
        if only_res:
            problems.append(f"columns added: {', '.join(only_res)}")

    rk = {tuple(r[k] for k in key): r for r in ref}
    sk = {tuple(r[k] for k in key): r for r in res}
    missing, extra = sorted(set(rk) - set(sk)), sorted(set(sk) - set(rk))
    if missing:
        problems.append(f"{len(missing)} rows gone (e.g. {missing[:3]})")
    if extra:
        problems.append(f"{len(extra)} new rows (e.g. {extra[:3]})")

    worst = {}
    for col in set(ref[0]) & set(res[0]):
        if col in key:
            continue
        hi, hi_at, n_over, numeric = 0.0, None, 0, False
        for k in set(rk) & set(sk):
            a, b = as_float(rk[k][col]), as_float(sk[k][col])
            if a is None or b is None:
                if (rk[k][col] or "") != (sk[k][col] or ""):
                    n_over += 1
                    hi_at = hi_at or k
                continue
            numeric = True
            d = abs(a - b)
            if d > tol:
                n_over += 1
            if d > hi:
                hi, hi_at = d, k
        if n_over:
            kind = "max abs diff" if numeric else "text differs"
            worst[col] = (n_over, hi, hi_at)
            problems.append(f"{col}: {n_over} values over tol, "
                            f"{kind} {hi:.3g} at {hi_at}")
    return not problems, problems, worst


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tol", type=float, default=None)
    a = ap.parse_args()
    man_p = REF / "manifest.json"
    if not man_p.exists():
        sys.exit(f"no {man_p.relative_to(ROOT)}; nothing to verify against")
    man = json.loads(man_p.read_text())

    print(f"reference generated {man.get('generated_utc', '?')}"
          f" with IQ-TREE {man.get('iqtree_version', '?')}\n")
    ok_all = True
    for name, spec in man["files"].items():
        ok, problems, _ = compare(name, spec, a.tol)
        ok_all &= ok
        print(f"{'PASS' if ok else 'FAIL'}  {name}")
        for p in problems:
            print(f"        {p}")
    print()
    if ok_all:
        print("Every reference output reproduced within tolerance.")
    else:
        print("Some outputs moved. Check results/provenance.json against the\n"
              "versions in reference/manifest.json before assuming a real change.")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
