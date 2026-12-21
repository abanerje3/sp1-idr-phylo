"""Align full length with MAFFT L-INS-i and trim by column occupancy.

Writes data/full.aln.fa and data/trimmed.fa.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from common import load_config, run, need, read_fasta, DATA, argparser


def main() -> None:
    cfg = load_config(argparser(__doc__).parse_args().config)
    need("mafft"); need("trimal")
    aln, trimmed = DATA / "full.aln.fa", DATA / "trimmed.fa"

    p = run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet",
             "--thread", "2", str(DATA / "orthologs.fa")])
    aln.write_text(p.stdout)
    run(["trimal", "-in", str(aln), "-out", str(trimmed),
         "-gt", str(cfg["qc"]["trim_gap_threshold"]), "-cons", "30"])

    a, t = read_fasta(aln), read_fasta(trimmed)
    print(f"{len(a)} taxa: {len(next(iter(a.values())))} columns "
          f"-> {len(next(iter(t.values())))} after trimming")


if __name__ == "__main__":
    main()
