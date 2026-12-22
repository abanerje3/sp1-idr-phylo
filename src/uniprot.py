"""Read the reference protein's UniProt entry: features, folded core, regions.

Everything protein-specific that the pipeline needs about the reference comes
from here rather than from hand-written config, so re-pointing at another
protein means changing an accession.
"""
from __future__ import annotations
import re
from pathlib import Path

BASE = "https://rest.uniprot.org/uniprotkb"
# Feature keys that mark a folded, structured unit.
FOLDED = ("ZN_FING", "DOMAIN", "DNA_BIND")
# Keys worth carrying as per-residue annotation.
POINT = ("MOD_RES", "MOTIF", "SITE", "CROSSLNK", "ZN_FING", "BINDING", "ACT_SITE")


def entry_text(acc: str, cache_dir: Path, fetch_txt) -> str:
    """Cached UniProt flat file. `fetch_txt` takes an accession and returns the
    entry; src/fetchers.py supplies one."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    p = cache_dir / f"{acc}.txt"
    if not p.exists():
        p.write_text(fetch_txt(acc))
    return p.read_text()


def features(txt: str) -> list[dict]:
    """Positional features from a UniProtKB flat file."""
    feats, cur = [], None
    for ln in txt.splitlines():
        if ln.startswith("FT   ") and ln[5] != " ":
            parts = ln[5:].split()
            m = re.match(r"(\d+)\.\.(\d+)$|^(\d+)$", parts[1] if len(parts) > 1 else "")
            if m:
                a = int(m.group(1) or m.group(3)); b = int(m.group(2) or m.group(3))
                cur = {"key": parts[0], "start": a, "end": b, "note": ""}
                feats.append(cur)
            else:
                cur = None
        elif ln.startswith("FT  ") and cur is not None and "/note=" in ln:
            cur["note"] = ln.split("/note=", 1)[1].strip().strip('"')
    return feats


def sequence_length(txt: str) -> int:
    m = re.search(r"^ID\s+\S+\s+\w+;\s+(\d+) AA", txt, re.M)
    if m:
        return int(m.group(1))
    return len("".join(ln.replace(" ", "") for ln in
                       txt.split("\nSQ ")[1].split("\n")[1:] if not ln.startswith("//")))


def folded_span(feats: list[dict]) -> tuple[int, int]:
    """First..last residue of the folded core (zinc fingers, domains, DNA-binding).

    This is what separates the disordered region from the structured one, so it
    sets the IDR boundary for every composition trait downstream.
    """
    hits = [f for f in feats if f["key"] in FOLDED]
    if not hits:
        raise SystemExit(
            "No ZN_FING, DOMAIN or DNA_BIND feature in the reference UniProt entry, "
            "so the folded core cannot be located. Set `folded_span: [start, end]` "
            "in the config for this protein.")
    return min(f["start"] for f in hits), max(f["end"] for f in hits)


def region_partition(feats: list[dict], length: int, min_block: int = 4) -> list[list]:
    """A non-overlapping [start, end, name] partition of the reference.

    UniProt regions overlap freely (a 'Disordered' REGION typically spans several
    named ones), so each residue is assigned to the most specific feature that
    covers it: a folded unit first, then the shortest named REGION, then a
    generic one. Runs are merged and slivers absorbed into their neighbour.
    """
    def priority(f):
        if f["key"] in FOLDED:
            return (0, f["end"] - f["start"])
        generic = f["note"].strip().lower() in ("disordered", "", "polar residues",
                                                "low complexity")
        return (2 if generic else 1, f["end"] - f["start"])

    folded = [f for f in feats if f["key"] in FOLDED]
    # A REGION spanning more than one folded unit is a binding/interaction
    # annotation, not a structural block: it would relabel the linkers between
    # domains after the thing that binds across them.
    def spans_many(f):
        return sum(1 for g in folded if f["start"] <= g["start"] and g["end"] <= f["end"]) > 1
    usable = [f for f in feats
              if f["key"] in FOLDED or (f["key"] == "REGION" and not spans_many(f))]
    owner = [None] * (length + 1)
    for f in sorted(usable, key=priority, reverse=True):      # best priority written last
        name = f["note"] or f["key"]
        if f["key"] in FOLDED and f["note"]:
            name = f["note"]
        for p in range(max(1, f["start"]), min(length, f["end"]) + 1):
            owner[p] = name

    GENERIC = ("disordered", "polar residues", "low complexity", "compositional bias")
    blocks: list[list] = []
    for p in range(1, length + 1):
        nm = owner[p] or "unannotated"
        if nm.strip().lower() in GENERIC:      # adds nothing to a partition of an IDR
            nm = "unannotated"
        if blocks and blocks[-1][2] == nm and blocks[-1][1] == p - 1:
            blocks[-1][1] = p
        else:
            blocks.append([p, p, nm])

    merged: list[list] = []
    for b in blocks:
        if merged and merged[-1][2] == b[2]:
            merged[-1][1] = b[1]
        elif merged and (b[1] - b[0] + 1) < min_block:
            merged[-1][1] = b[1]                               # absorb sliver leftwards
        else:
            merged.append(b)
    while len(merged) > 1 and (merged[0][1] - merged[0][0] + 1) < min_block:
        merged[1][0] = merged[0][0]                            # nothing to the left: go right
        merged.pop(0)
    for b in merged:
        if b[2] == "unannotated":
            b[2] = f"linker {b[0]}-{b[1]}"
    return merged
