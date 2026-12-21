# sp1-idr-phylo

A phylogenetic pipeline for how a transcription factor's intrinsically
disordered region has evolved, built around human Sp1 and written to be
re-pointed at other proteins by editing one config file.

## What it does

1. **`s01_orthologs.py`** — pulls orthologs from Ensembl Compara, replaces any
   species whose Ensembl canonical transcript is not the orthologous isoform
   (`isoform_overrides` in the config), runs length QC and warns on N-terminal\n   mismatches. The folded core comes from the reference UniProt entry.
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

Copy `config/sp1.yaml` and change two things:

- `reference` — UniProt accession, Ensembl gene ID and species
- `taxa` — the species to include

Everything else is derived:

| what | where it comes from | override |
|---|---|---|
| folded core (sets the IDR boundary) | UniProt `ZN_FING` / `DOMAIN` / `DNA_BIND` | `folded_span:` |
| region partition | the UniProt feature table | `regions:` |
| species topology | NCBI Taxonomy | `species_tree:` |

Nothing in `src/` is specific to one protein family. `s01` no longer detects
domains per sequence: the folded core is located once on the reference, and
each ortholog's IDR boundary is whatever aligns to it (`s05`).

`isoform_overrides` is the one field that needs a human. Start it empty: `s01`
warns when an ortholog's N-terminus disagrees with the reference, which is
what a wrong isoform looks like, and you add the corrections it names.

## Status

Stages 2-6 run end to end and reproduce the results in NOTES.md. Stage 1 talks
to Ensembl and UniProt over plain HTTPS; it was written against those APIs but
has not been run in an environment that allows those requests, so check its
first run. Findings and caveats are in NOTES.md.
