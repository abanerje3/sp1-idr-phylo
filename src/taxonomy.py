"""Build a species topology from NCBI Taxonomy.

The tree is taxonomy, not a published phylogeny: it is a scaffold onto which
branch lengths are fitted, and NCBI is conservative, so it contains
polytomies. Those are resolved arbitrarily (as a comb, in input order) and the
affected nodes are listed, because IQ-TREE's -te wants a bifurcating tree.
Override the whole thing by setting `species_tree` in the config.

Lineages are cached in data/lineages.json so later runs need no network.
"""
from __future__ import annotations
import json, re, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = "sp1-idr-phylo/0.1"
# Ensembl decorates some species names with assembly or sex suffixes.
ENSEMBL_SUFFIX = re.compile(r"_(picr|female|male|gca\d+|hybrid)$")


def _get(url: str, tries: int = 4) -> str:
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=60) as r:
                time.sleep(0.34)          # NCBI: <=3 requests/second
                return r.read().decode()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(2 ** i)
    raise RuntimeError(url)


def species_to_query(name: str) -> str:
    return ENSEMBL_SUFFIX.sub("", name).replace("_", " ")


def fetch_lineages(taxa: list[str], cache: Path | None = None) -> dict[str, list[str]]:
    """{species: [ancestor names, root first, species last]}, NCBI ranks included."""
    known: dict[str, list[str]] = {}
    if cache and cache.exists():
        known = json.loads(cache.read_text())
    todo = [t for t in taxa if t not in known]
    if todo:
        ids = {}
        for sp in todo:
            q = urllib.parse.quote(species_to_query(sp))
            js = json.loads(_get(f"{EUTILS}/esearch.fcgi?db=taxonomy&term={q}&retmode=json"))
            hits = js.get("esearchresult", {}).get("idlist", [])
            if not hits:
                raise SystemExit(f"NCBI Taxonomy has no match for {sp!r} "
                                 f"(searched {species_to_query(sp)!r}). "
                                 f"Fix the name, or set species_tree in the config.")
            ids[sp] = hits[0]
        xml = _get(f"{EUTILS}/efetch.fcgi?db=taxonomy&id={','.join(ids.values())}&retmode=xml")
        # Parse properly: <LineageEx> nests <Taxon> elements, so a regex over the
        # whole document mis-pairs fields across records.
        root = ET.fromstring(xml)
        by_id = {}
        for tx in root.findall("Taxon"):            # direct children only
            tid = tx.findtext("TaxId")
            sci = tx.findtext("ScientificName") or ""
            lin = [s.strip() for s in (tx.findtext("Lineage") or "").split(";") if s.strip()]
            if tid:
                by_id[tid] = lin + [sci]
            for alt in tx.findall("AkaTaxIds/TaxId"):   # merged taxids
                if alt.text:
                    by_id[alt.text] = lin + [sci]
        for sp, tid in ids.items():
            if tid not in by_id:
                raise SystemExit(f"NCBI returned no lineage for {sp!r} (taxid {tid})")
            known[sp] = by_id[tid]
        if cache:
            cache.parent.mkdir(exist_ok=True)
            cache.write_text(json.dumps(known, indent=1, sort_keys=True))
    return {t: known[t] for t in taxa}


def _nest(taxa: list[str], lineages: dict[str, list[str]], depth: int,
          polytomies: list[str]) -> str:
    if len(taxa) == 1:
        return taxa[0]
    groups: dict[str, list[str]] = {}
    for t in taxa:
        lin = lineages[t]
        key = lin[depth] if depth < len(lin) else t
        groups.setdefault(key, []).append(t)
    if len(groups) == 1:                      # shared ancestor, descend
        return _nest(taxa, lineages, depth + 1, polytomies)
    kids = [_nest(v, lineages, depth + 1, polytomies) for v in groups.values()]
    if len(kids) > 2:                         # NCBI polytomy -> arbitrary comb
        parent = next(iter(lineages[taxa[0]][depth - 1:depth]), "root")
        polytomies.append(f"{parent} ({len(kids)} children)")
        node = kids[-1]
        for k in reversed(kids[:-1]):
            node = f"({k},{node})"
        return node
    return "(" + ",".join(kids) + ")"


def topology(taxa: list[str], cache: Path | None = None) -> tuple[str, list[str]]:
    """Newick topology (no branch lengths) plus a list of arbitrarily resolved nodes."""
    lineages = fetch_lineages(sorted(taxa), cache)
    polytomies: list[str] = []
    nwk = _nest(sorted(taxa), lineages, 0, polytomies)
    if not nwk.startswith("("):
        nwk = f"({nwk})"
    return nwk + ";", polytomies
