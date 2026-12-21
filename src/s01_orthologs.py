"""Fetch orthologs from Ensembl Compara, apply isoform overrides and QC.

Writes data/orthologs.fa and data/orthologs.json.
"""
from __future__ import annotations
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import json, re
from common import load_config, get, write_fasta, DATA, argparser

ENS = "https://rest.ensembl.org"
UNI = "https://rest.uniprot.org/uniprotkb"
ZF = re.compile(r"C.{2,4}C.{12}H.{3,5}H")


def zinc_fingers(seq: str) -> list[tuple[int, int]]:
    out, kept, i = [], [], 0
    while i < len(seq):
        m = ZF.search(seq, i)
        if not m:
            break
        out.append((m.start() + 1, m.end())); i = m.start() + 1
    for a, b in out:
        if not kept or a > kept[-1][1] - 6:
            kept.append((a, b))
    return kept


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
    records[ref["species"]] = {"species": ref["species"], "gene_id": ref["ensembl_gene"],
                               "protein_id": ref["uniprot"], "ortholog_type": "reference",
                               "source": "uniprot", "seq": "".join(fa.splitlines()[1:])}

    # Ensembl's canonical transcript is not always the orthologous isoform.
    for sp, acc in (cfg.get("isoform_overrides") or {}).items():
        if sp not in records:
            continue
        fa = get(f"{UNI}/{acc}.fasta", "uniprot", accept="text/plain")
        s = "".join(fa.splitlines()[1:])
        print(f"  isoform override {sp}: {len(records[sp]['seq'])} -> {len(s)} aa ({acc})")
        records[sp].update(seq=s, protein_id=acc, source="uniprot",
                           note="isoform override; Ensembl canonical was a different 5' exon")

    missing = want - set(records)
    if missing:
        print("  WARNING no ortholog returned for:", ", ".join(sorted(missing)))

    kept = {}
    for sp, r in records.items():
        if sp in (cfg.get("exclude") or {}):
            print(f"  excluded {sp}: {cfg['exclude'][sp]}"); continue
        if len(r["seq"]) < cfg["qc"]["min_length"]:
            print(f"  QC drop {sp}: {len(r['seq'])} aa < min_length"); continue
        zf = zinc_fingers(r["seq"])
        if not zf:
            print(f"  QC drop {sp}: no C2H2 array detected"); continue
        r["n_zf"], r["dbd_start"], r["dbd_end"] = len(zf), zf[0][0], zf[-1][1]
        if sp in (cfg.get("flag") or {}):
            r["flag"] = cfg["flag"][sp]
        kept[sp] = r

    write_fasta(DATA / "orthologs.fa", {k: v["seq"] for k, v in kept.items()})
    (DATA / "orthologs.json").write_text(json.dumps(kept, indent=1))
    print(f"kept {len(kept)} sequences -> data/orthologs.fa")


if __name__ == "__main__":
    main()
