"""Shared helpers: config, rate-limited HTTP, FASTA I/O, paths."""
from __future__ import annotations
import json, os, re, subprocess, sys, time, urllib.parse, urllib.request
from pathlib import Path
import yaml

REPO = Path(__file__).resolve().parent.parent
DATA, RESULTS = REPO / "data", REPO / "results"
UA = "sp1-idr-phylo/0.1 (https://github.com/)"
_last: dict[str, float] = {}


def load_config(path: str | Path) -> dict:
    cfg = yaml.safe_load(Path(path).read_text())
    cfg["_repo"] = REPO
    DATA.mkdir(exist_ok=True); RESULTS.mkdir(exist_ok=True)
    return cfg


def get(url: str, host_key: str, accept: str = "application/json",
        min_interval: float = 0.35, tries: int = 4):
    """GET with a per-host rate limit and retry on 429/5xx."""
    for attempt in range(tries):
        wait = min_interval - (time.time() - _last.get(host_key, 0.0))
        if wait > 0:
            time.sleep(wait)
        req = urllib.request.Request(url, headers={"Accept": accept, "User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                _last[host_key] = time.time()
                body = r.read().decode()
            return json.loads(body) if accept == "application/json" else body
        except urllib.error.HTTPError as e:
            _last[host_key] = time.time()
            if e.code in (429, 500, 502, 503, 504) and attempt < tries - 1:
                time.sleep(2 ** attempt)
                continue
            raise
    raise RuntimeError(f"giving up on {url}")


def read_fasta(path) -> dict[str, str]:
    seqs, name = {}, None
    for ln in Path(path).read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(path, seqs: dict[str, str]) -> None:
    with open(path, "w") as fh:
        for k, v in seqs.items():
            fh.write(f">{k}\n{v}\n")


def run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    """Run an external binary, echoing it, and fail loudly."""
    print("  $", " ".join(cmd), flush=True)
    p = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if p.returncode != 0:
        sys.exit(f"FAILED ({p.returncode}): {' '.join(cmd)}\n{p.stderr[-2000:]}")
    return p


def need(binary: str) -> None:
    from shutil import which
    if which(binary) is None:
        sys.exit(f"{binary} not on PATH. See environment.yml.")


def argparser(desc: str):
    import argparse
    ap = argparse.ArgumentParser(description=desc)
    ap.add_argument("--config", default=str(REPO / "config" / "sp1.yaml"))
    return ap
