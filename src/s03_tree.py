"""Fit ML branch lengths onto the species topology.

The topology is NOT inferred from the protein; see NOTES.md. It comes from
NCBI Taxonomy unless `species_tree` is set in the config.
Writes results/scaffold_tree.nwk.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import json, shutil
from common import load_config, run, need, read_fasta, DATA, RESULTS, argparser
import taxonomy


def main() -> None:
    cfg = load_config(argparser(__doc__).parse_args().config)
    need("iqtree")
    taxa = sorted(read_fasta(DATA / "orthologs.fa"))
    sp = DATA / "species.tre"

    if cfg.get("species_tree"):
        sp.write_text(" ".join(cfg["species_tree"].split()) + "\n")
        print(f"topology: from config ({len(taxa)} taxa)")
    else:
        nwk, poly = taxonomy.topology(taxa, cache=DATA / "lineages.json")
        sp.write_text(nwk + "\n")
        print(f"topology: NCBI Taxonomy, {len(taxa)} taxa")
        if poly:
            print("  polytomies resolved arbitrarily (NCBI does not resolve these):")
            for q in poly:
                print(f"    {q}")
            print("  Set `species_tree` in the config to impose a published topology.")

    run(["iqtree", "-s", str(DATA / "trimmed.fa"), "-te", str(sp),
         "-m", cfg["models"]["tree"], "--prefix", str(DATA / "tree"),
         "--quiet", "-redo", "-T", "2",
         "-seed", str(cfg.get("iqtree_seed", 12345))])
    shutil.copy(DATA / "tree.treefile", RESULTS / "scaffold_tree.nwk")
    print("wrote results/scaffold_tree.nwk")


if __name__ == "__main__":
    main()
