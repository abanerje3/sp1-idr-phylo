"""Fit ML branch lengths onto the accepted species topology.

The topology is NOT inferred from the protein; see NOTES.md.
Writes results/scaffold_tree.nwk.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import shutil
from common import load_config, run, need, DATA, RESULTS, argparser


def main() -> None:
    cfg = load_config(argparser(__doc__).parse_args().config)
    need("iqtree")
    sp = DATA / "species.tre"
    sp.write_text(" ".join(cfg["species_tree"].split()) + "\n")
    run(["iqtree", "-s", str(DATA / "trimmed.fa"), "-te", str(sp),
         "-m", cfg["models"]["tree"], "--prefix", str(DATA / "tree"),
         "--quiet", "-redo", "-T", "2"])
    shutil.copy(DATA / "tree.treefile", RESULTS / "scaffold_tree.nwk")
    print("wrote results/scaffold_tree.nwk")


if __name__ == "__main__":
    main()
