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

ENS = "https://rest.ensembl.org"
UNI = "https://rest.uniprot.org/uniprotkb"


def nterm_identity(seq: str, ref: str, n: int = 30) -> float:
    """Crude N-terminal agreement, used only to flag a wrong isoform."""
    a, b = seq[:n], ref[:n]
    if not a or not b:
        return 0.0
    return sum(x == y for x, y in zip(a, b)) / min(len(a), len(b))


def main() -> None:
    cfg = load_config(argparser(__doc__).parse_args().config)
    ref, want = cfg["reference"], set(cfg["taxa"])

    hom = get(f"{ENS}/homology/id/{ref['species']}/{ref['ensembl_gene']}"
              f"?type=orthologues;format=condensed", "ensembl")
    homologies = hom["data"][0]["homologies"]
    print(f"Compara returned {len(homologies)} orthologues")

    records, seen = {}, set()
    for h in homologies:
        sp = h["species"]
        if sp not in want or sp in seen:
            continue
        seen.add(sp)
        fa = get(f"{ENS}/sequence/id/{h['protein_id']}?type=protein",
                 "ensembl", accept="text/x-fasta")
        records[sp] = {"species": sp, "gene_id": h["id"], "protein_id": h["protein_id"],
                       "ortholog_type": h["type"], "source": "ensembl",
                       "seq": "".join(fa.splitlines()[1:])}

    fa = get(f"{UNI}/{ref['uniprot']}.fasta", "uniprot", accept="text/plain")
    ref_seq = "".join(fa.splitlines()[1:])
    records[ref["species"]] = {"species": ref["species"], "gene_id": ref["ensembl_gene"],
                               "protein_id": ref["uniprot"], "ortholog_type": "reference",
                               "source": "uniprot", "seq": ref_seq}

    for sp, acc in (cfg.get("isoform_overrides") or {}).items():
        if sp not in records:
            continue
        fa = get(f"{UNI}/{acc}.fasta", "uniprot", accept="text/plain")
        s = "".join(fa.splitlines()[1:])
        print(f"  isoform override {sp}: {len(records[sp]['seq'])} -> {len(s)} aa ({acc})")
        records[sp].update(seq=s, protein_id=acc, source="uniprot",
                           note="isoform override; Ensembl canonical used a different 5' exon")

    missing = want - set(records)
    if missing:
        print("  WARNING no ortholog returned for:", ", ".join(sorted(missing)))

    # folded core, from the reference entry
    span = cfg.get("folded_span")
    if span:
        span = tuple(span)
        print(f"  folded core from config: {span[0]}-{span[1]}")
    else:
        txt = uniprot.entry_text(ref["uniprot"], DATA, get)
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
        ident = nterm_identity(r["seq"], ref_seq)
        r["nterm_identity"] = round(ident, 3)
        if sp != ref["species"] and ident < cfg["qc"].get("min_nterm_identity", 0.4):
            flagged.append((sp, ident))
        if sp in (cfg.get("flag") or {}):
            r["flag"] = cfg["flag"][sp]
        kept[sp] = r

    if flagged:
        print("\n  N-TERMINAL MISMATCH -- probably the wrong isoform, not evolution:")
        for sp, i in sorted(flagged, key=lambda x: x[1]):
            print(f"    {sp:28s} {i:.0%} identity to the reference over the first 30 aa")
        print("  Check these in UniProt and add any corrections to `isoform_overrides`.\n")

    write_fasta(DATA / "orthologs.fa", {k: v["seq"] for k, v in kept.items()})
    (DATA / "orthologs.json").write_text(json.dumps(
        {"folded_span": list(span), "reference": ref["species"], "records": kept}, indent=1))
    print(f"kept {len(kept)} sequences -> data/orthologs.fa")


if __name__ == "__main__":
    main()
