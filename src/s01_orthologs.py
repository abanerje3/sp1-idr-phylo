"""Fetch orthologs from Ensembl Compara, apply isoform overrides and QC.

The folded core is taken from the reference's UniProt entry, not detected per
sequence, so nothing here is specific to one protein family. Each ortholog's
own IDR boundary is derived later, from the alignment (s05).

Writes data/orthologs.fa and data/orthologs.json.
"""
from __future__ import annotations
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import json
from common import load_config, get, write_fasta, DATA, argparser
import uniprot
from fetchers import make_fetcher

ENS = "https://rest.ensembl.org"
UNI = "https://rest.uniprot.org/uniprotkb"


def nterm_match(seq: str, ref: str, n: int = 30, max_shift: int = 200):
    """Where the two N-termini line up, allowing either one to be the longer.

    Returns (identity, offset_in_ref, offset_in_seq). Only prefixes are tried,
    which is enough for the thing this guards against -- an alternative 5' exon,
    which inserts or removes a block at the very start -- and avoids pulling a
    full aligner into the first stage.

    Both directions are needed. Dog lacks human's first 7 residues, so the
    reference has to slide; a macaque transcript with an extra 5' exon starts
    61 residues early, so the ortholog has to. Sliding only one direction scores
    the other case as noise.
    """
    if not seq or not ref:
        return 0.0, 0, 0
    def score(i, j):
        a, b = ref[i:i + n], seq[j:j + n]
        m = min(len(a), len(b))
        return (sum(x == y for x, y in zip(a, b)) / m) if m == n else 0.0
    best = (0.0, 0, 0)
    for i in range(0, min(max_shift, len(ref)) + 1):
        sc = score(i, 0)
        if sc > best[0]:
            best = (sc, i, 0)
    for j in range(0, min(max_shift, len(seq)) + 1):
        sc = score(0, j)
        if sc > best[0]:
            best = (sc, 0, j)
    return best


def nterm_verdict(seq, ref, ident, off_ref, off_seq, qc):
    """Why this ortholog is worth a human look, or None.

    Deliberately narrow. Low identity to a reference 450 My away is ordinary
    divergence, not a defect, and flagging it buries the real cases: on Sp1 the
    naive test flagged 14 of 23 orthologs and both genuine isoform errors were
    among the noise. What is diagnostic is a start that is displaced but still
    matches well, or a sequence meaningfully longer than the reference.
    """
    gain = len(seq) - len(ref)
    min_gain = max(qc.get("max_length_gain", 15),
                   int(0.02 * len(ref)))
    if ident >= qc.get("min_nterm_identity", 0.5) and max(off_ref, off_seq) > 10:
        return (f"starts {max(off_ref, off_seq)} residues "
                f"{'into the reference' if off_ref > off_seq else 'before the reference'}"
                f" at {ident:.0%} identity")
    if gain > min_gain:
        return f"{gain:+d} aa vs the reference; check for an extra 5' exon"
    return None


def main() -> None:
    ap = argparser(__doc__)
    ap.add_argument("--fetcher", default="http", choices=("http", "skill", "auto"),
                    help="where sequences come from; http is the real one "
                         "(see src/fetchers.py)")
    a = ap.parse_args()
    cfg = load_config(a.config)
    ref, want = cfg["reference"], set(cfg["taxa"])

    fetch = make_fetcher(a.fetcher, get, cfg.get("ensembl_host"))
    homologies = fetch.orthologs(ref["species"], ref["ensembl_gene"])
    print(f"Compara returned {len(homologies)} orthologues "
          f"(via {fetch.name}); config asks for {len(want)}")

    records, seen = {}, set()
    for h in homologies:
        sp = h["species"]
        if sp not in want or sp in seen:
            continue
        seen.add(sp)
        records[sp] = {"species": sp, "gene_id": h["gene_id"],
                       "protein_id": h["protein_id"],
                       "ortholog_type": h["type"], "source": "ensembl",
                       "seq": fetch.protein_seq(h["protein_id"])}

    ref_seq = fetch.uniprot_seq(ref["uniprot"])
    records[ref["species"]] = {"species": ref["species"], "gene_id": ref["ensembl_gene"],
                               "protein_id": ref["uniprot"], "ortholog_type": "reference",
                               "source": "uniprot", "seq": ref_seq}

    for sp, acc in (cfg.get("isoform_overrides") or {}).items():
        if sp not in records:
            continue
        s = fetch.uniprot_seq(acc)
        print(f"  isoform override {sp}: {len(records[sp]['seq'])} -> {len(s)} aa ({acc})")
        records[sp].update(seq=s, protein_id=acc, source="uniprot",
                           note="isoform override; Ensembl canonical used a different 5' exon")

    missing = want - set(records)
    if missing:
        print("  WARNING no ortholog returned for:", ", ".join(sorted(missing)))

    # folded core, from the reference entry
    spans = [tuple(x) for x in cfg["folded_spans"]] if cfg.get("folded_spans") else None
    span = cfg.get("folded_span") or (spans and (spans[0][0], spans[-1][1]))
    if span:
        span = tuple(span)
        print(f"  folded core from config: {span[0]}-{span[1]}")
    else:
        txt = uniprot.entry_text(ref["uniprot"], DATA, fetch.uniprot_txt)
        spans = spans or uniprot.folded_spans(uniprot.features(txt))
        span = uniprot.folded_span(uniprot.features(txt))
        print(f"  folded core from UniProt {ref['uniprot']}: {span[0]}-{span[1]}")

    kept, flagged = {}, []
    for sp, r in records.items():
        if sp in (cfg.get("exclude") or {}):
            print(f"  excluded {sp}: {cfg['exclude'][sp]}")
            continue
        if len(r["seq"]) < cfg["qc"]["min_length"]:
            print(f"  QC drop {sp}: {len(r['seq'])} aa < min_length")
            continue
        ident, off_ref, off_seq = nterm_match(r["seq"], ref_seq)
        r["nterm_identity"] = round(ident, 3)
        r["nterm_offset_ref"] = off_ref
        r["nterm_offset_seq"] = off_seq
        r["length_vs_reference"] = len(r["seq"]) - len(ref_seq)
        why = (None if sp == ref["species"] else
               nterm_verdict(r["seq"], ref_seq, ident, off_ref, off_seq, cfg["qc"]))
        if why:
            flagged.append((sp, why))
        if sp in (cfg.get("flag") or {}):
            r["flag"] = cfg["flag"][sp]
        kept[sp] = r

    if flagged:
        print("\n  N-TERMINUS WORTH CHECKING -- usually an alternative 5' exon,"
              "\n  i.e. the wrong isoform rather than evolution:")
        for sp, why in sorted(flagged):
            print(f"    {sp:28s} {why}")
        print("  Check these in UniProt and add any corrections to "
              "`isoform_overrides`.\n")

    write_fasta(DATA / "orthologs.fa", {k: v["seq"] for k, v in kept.items()})
    (DATA / "orthologs.json").write_text(json.dumps(
        {"folded_span": list(span),
         "folded_spans": [list(x) for x in (spans or [span])],
         "reference": ref["species"], "records": kept}, indent=1))
    print(f"kept {len(kept)} sequences -> data/orthologs.fa")


if __name__ == "__main__":
    main()
