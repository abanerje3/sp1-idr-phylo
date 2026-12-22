# data/ — intermediate files, by producing stage

These are regenerable; `.gitignore` excludes them from the repo. Kept here so the
analysis can be re-run without re-fetching from Ensembl and UniProt.

| File | Written by | Holds |
|---|---|---|
| `P08047.txt` | `s01_orthologs.py` | cached UniProt flat file for the reference; source of the folded span and the region partition |
| `lineages.json` | `s03_tree.py` (via `taxonomy.py`) | NCBI Taxonomy lineages per taxon, used to build the species topology |
| `orthologs.json` | `s01_orthologs.py` | the ortholog set: per taxon the species, gene and protein ids, ortholog type, source and sequence, plus `folded_span` and `reference` |
| `orthologs.fa` | `s01_orthologs.py` | the same sequences as FASTA |
| `species.tre` | `s03_tree.py` | the fixed species topology that branch lengths are fitted onto |
| `full.aln.fa` | `s02_align.py` | MAFFT L-INS-i alignment of the full-length orthologs |
| `rates_input.fa` | `s04_site_rates.py` | `full.aln.fa` minus the excluded taxa; the alignment IQ-TREE actually scores |
| `rates.treefile` | `s04_site_rates.py` | the fixed topology with ML branch lengths, in expected substitutions per site |
| `rates.rate` | `s04_site_rates.py` | IQ-TREE per-site empirical-Bayes rates, indexed by alignment column |
| `regions.json` | `s04_site_rates.py` | the resolved region partition as `[start, end, name]` in reference coordinates |
| `sites.json` | `s04_site_rates.py` | per reference position: `human_pos`, `aa`, `aln_col`, `region`, `rate`, `identity`, `occupancy` |

`aln_col` in `sites.json` is the 1-based column in `full.aln.fa`; it is the join key
between reference coordinates and anything computed on the alignment.
