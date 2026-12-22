#!/usr/bin/env python3
"""Record exactly what produced this run, into results/provenance.json.

The published Sp1 numbers came from IQ-TREE 3.1.4, but that was only
recoverable afterwards by digging a version banner out of a log file that
.gitignore excludes, and the MAFFT version was not recoverable at all. This
runs at the end of every pipeline invocation so that never happens again.

    python scripts/provenance.py --config config/sp1.yaml
"""
import argparse, json, os, platform, re, shutil, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path

BINARIES = {
    "iqtree": ["--version"],
    "mafft": ["--version"],
    "trimal": ["--version"],
}
PACKAGES = ["numpy", "scipy", "pandas", "matplotlib", "dendropy", "pyyaml",
            "torch", "biotite", "tqdm", "loguru", "zstandard"]


def binary_version(name, flag):
    path = shutil.which(name)
    if not path:
        return {"found": False}
    try:
        p = subprocess.run([path] + flag, capture_output=True, text=True,
                           timeout=30)
        text = (p.stdout + p.stderr).strip()
    except Exception as e:                                    # noqa: BLE001
        return {"found": True, "path": path, "error": str(e)}
    first = next((l for l in text.splitlines() if l.strip()), "")
    m = re.search(r"\b(\d+\.\d+(?:\.\d+)?)\b", first)
    return {"found": True, "path": path, "version": m.group(1) if m else None,
            "banner": first[:200]}


def package_versions():
    import importlib.metadata as md
    out = {}
    for p in PACKAGES:
        try:
            out[p] = md.version(p)
        except Exception:                                     # noqa: BLE001
            out[p] = None
    return out


def ensembl_release(host):
    """Which Ensembl release the host is serving, or None if unreachable.

    Never fatal: provenance must not be the thing that breaks a run.
    """
    import json as _j, urllib.request
    try:
        url = host.rstrip("/") + "/info/data?content-type=application/json"
        with urllib.request.urlopen(url, timeout=20) as r:
            return _j.loads(r.read()).get("releases", [None])[0]
    except Exception:                                         # noqa: BLE001
        return None


def git_state(root):
    def g(*a):
        try:
            return subprocess.run(["git", "-C", str(root)] + list(a),
                                  capture_output=True, text=True,
                                  timeout=15).stdout.strip() or None
        except Exception:                                     # noqa: BLE001
            return None
    dirty = g("status", "--porcelain")
    return {"commit": g("rev-parse", "HEAD"),
            "branch": g("rev-parse", "--abbrev-ref", "HEAD"),
            "dirty": bool(dirty),
            "uncommitted_files": len(dirty.splitlines()) if dirty else 0}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", required=True)
    a = ap.parse_args()
    import yaml
    cfg = yaml.safe_load(open(a.config))
    root = Path(a.config).resolve().parent.parent

    prov = {
        "recorded_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "config": str(Path(a.config)),
        "config_name": cfg.get("name"),
        "git": git_state(root),
        "python": sys.version.split()[0],
        "platform": f"{platform.system()} {platform.machine()}",
        "binaries": {n: binary_version(n, f) for n, f in BINARIES.items()},
        "packages": package_versions(),
        "sources": {
            # The one that drifts. See config `ensembl_host`.
            "ensembl_host": cfg.get("ensembl_host", "https://rest.ensembl.org"),
            "uniprot": "https://rest.uniprot.org/uniprotkb",
            "reference_accession": cfg.get("reference", {}).get("uniprot"),
            "ensembl_release_seen": ensembl_release(
                cfg.get("ensembl_host", "https://rest.ensembl.org")),
        },
        "models": cfg.get("models"),
        "iqtree_seed": cfg.get("iqtree_seed"),
    }
    out = root / "results" / "provenance.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(prov, indent=2) + "\n")

    iq = prov["binaries"]["iqtree"]
    print(f"wrote {out.relative_to(root)}")
    print(f"  iqtree   {iq.get('version') or 'NOT FOUND'}")
    print(f"  mafft    {prov['binaries']['mafft'].get('version') or 'NOT FOUND'}")
    rel = prov["sources"]["ensembl_release_seen"]
    print(f"  ensembl  {prov['sources']['ensembl_host']}"
          f"  (release {rel})" if rel else
          f"  ensembl  {prov['sources']['ensembl_host']}  (release not reached)")
    if prov["git"]["dirty"]:
        print(f"  WARNING: {prov['git']['uncommitted_files']} uncommitted files; "
              "this run is not reproducible from the commit alone")
    if iq.get("version") and not iq["version"].startswith("3.1.4"):
        print(f"  WARNING: reference results used IQ-TREE 3.1.4, found "
              f"{iq['version']}; site rates will differ")


if __name__ == "__main__":
    main()
