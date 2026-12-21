# sp1-idr-phylo

A phylogenetic pipeline for how a transcription factor's intrinsically
disordered region has evolved, built around human Sp1 and written to be
re-pointed at other proteins by editing one config file.

## What it does

1. **`s01_orthologs.py`** — pulls orthologs from Ensembl Compara, replaces any
   species whose Ensembl canonical transcript is not the orthologous isoform
   (`isoform_overrides` in the config), runs length and C2H2-array QC.
2. **`s02_align.py`** — MAFFT L-INS-i full length, then trimAl by column occupancy.
3. **`s03_tree.py`** — fits ML branch lengths onto an **accepted species topology**.
   The topology is not inferred from the protein; see NOTES.
4. **`s04_site_rates.py`** — IQ-TREE empirical-Bayes per-site rates, mapped back to
   reference coordinates and summarised over regions taken from the UniProt
   feature table.
5. **`s05_comparative.py`** — fits Brownian motion, Ornstein-Uhlenbeck and white
   noise to IDR composition traits on the scaffold tree.
6. **`s06_figures.py`** — rate profile along the protein plus region and model summaries.

## Install

```bash
conda env create -f environment.yml      # brings mafft, iqtree, trimal + python deps
conda activate sp1-idr-phylo
```

Without conda: `pip install -r requirements.txt` and put `mafft`, `iqtree` and
`trimal` on your PATH yourself.

## Run

```bash
make                      # the whole pipeline
make tree                 # or one stage at a time
make CONFIG=config/phf14.yaml
```

Intermediates land in `data/`, deliverables in `results/`. Both are gitignored
apart from their `.gitkeep`, so the repo stays small.

## Re-pointing at another protein

Copy `config/sp1.yaml`, then change:

- `reference` — UniProt accession and Ensembl gene ID of the new protein
- `taxa` and `species_tree` — these must list the same species
- `regions` — a non-overlapping partition of the new reference
- `isoform_overrides` — start empty, fill in after the first run (see NOTES)

Nothing in `src/` is Sp1-specific except the C2H2 regex in `s01`, which is used
only to locate the folded domain and to decide where the IDR ends. For a
protein with a different folded domain, replace `zinc_fingers()` with whatever
locates that domain.

## Status

Written from an exploratory session; stages 2-6 reproduce results obtained
there. Stage 1 was rewritten against the raw Ensembl and UniProt REST APIs and
should be checked on its first run. Findings and caveats are in NOTES.md.
