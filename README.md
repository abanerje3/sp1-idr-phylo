# sp1-idr-phylo

A phylogenetic pipeline for how a transcription factor's intrinsically
disordered region has evolved. Built around human Sp1, written to be re-pointed
at another protein by editing one config file.

It answers: which parts of the IDR are conserved, is that conservation in
sequence or only in bulk composition, does composition evolve under drift or
under selection, and — where the protein has a structured domain — are the
functionally important residues the constrained ones.

---

## Install

```bash
conda env create -f environment.yml     # mafft, iqtree 3.1.x, trimal + python deps
conda activate sp1-idr-phylo
```

Without conda: `pip install -r requirements.txt` and put `mafft`, `iqtree` and
`trimal` on your PATH yourself. **IQ-TREE must be 3.x** — see Reproducibility.

Note that `conda` installs IQ-TREE 3.1.x, while the published numbers came from
**3.1.4**, which bioconda does not carry (it is in Debian as `iqtree3`). That is
a patch-level difference and `make verify` is there to tell you whether it
matters for your run. For an exact match, install 3.1.4 from
[iqtree.org](http://www.iqtree.org/) and put it on your PATH ahead of conda's.

Stage 7 needs a separate 5.4 GB model and has its own guide:
[`docs/PEINT.md`](docs/PEINT.md).

## Check your install reproduces the published numbers

```bash
make verify
```

This diffs `results/` against the committed `reference/` outputs with
per-file tolerances. It needs a run first; `make` does that. A failure names
the file, the column, how far it moved and which row moved most, so you can
tell a version difference from a real change.

---

## Pointing it at a new protein

This is the main use. Copy the config and change two things:

```bash
cp config/sp1.yaml config/myprotein.yaml
make CONFIG=config/myprotein.yaml
```

| field | what to put |
|---|---|
| `reference` | UniProt accession, Ensembl gene ID, species |
| `taxa` | the species to include, one or two per divergence level |

Everything else is derived, with an override if you disagree:

| what | derived from | override |
|---|---|---|
| folded units (set the IDR boundaries) | the reference's UniProt `ZN_FING` / `DOMAIN` / `DNA_BIND`, merged when under 10 aa apart | `folded_spans:` |
| region partition | the reference's UniProt feature table | `regions:` |
| species topology | NCBI Taxonomy | `species_tree:` |

### The two things that need a human

**Picking taxa.** Ensembl returns far more orthologs than you want — 192 for
SP1. The config names 23 plus the reference. Choose for spread across
divergence levels, not for count: one or two per level, out to whatever
outgroup still aligns.

**`isoform_overrides`.** Ensembl's canonical transcript is not always the
orthologous isoform, and a wrong isoform quietly corrupts every downstream
coordinate. Start the field empty. `s01` flags any ortholog whose N-terminus
disagrees with the reference — either displaced while still matching well, or
meaningfully longer — and you add the corrections it names. For Sp1 it flags
two of 24, and both are real: `bos_taurus` ("starts 59 residues before the
reference at 93% identity") and `macaca_mulatta` ("+61 aa"). Both are
alternative 5′ exons.

Tune the flagging with `qc.min_nterm_identity` and `qc.max_length_gain` if your
protein's N-terminus is less well conserved.

---

## Stages

| | script | does |
|---|---|---|
| 1 | `s01_orthologs.py` | Ensembl Compara orthologs, isoform overrides, length and N-terminal QC |
| 2 | `s02_align.py` | MAFFT L-INS-i full length, then trimAl by column occupancy |
| 3 | `s03_tree.py` | ML branch lengths fitted onto an **accepted species topology**, not a tree inferred from the protein |
| 4 | `s04_site_rates.py` | IQ-TREE empirical-Bayes per-site rates, mapped to reference coordinates and summarised by region |
| 5 | `s05_comparative.py` | Brownian motion vs Ornstein-Uhlenbeck vs white noise on IDR composition traits |
| 6 | `s06_figures.py` | rate profile along the protein, region and model summaries |
| 7 | `s07_peint.py` | conservation beyond a generic evolutionary model ([`docs/PEINT.md`](docs/PEINT.md)) |
| 8 | `s08_structure.py` | AlphaFold pLDDT as a per-residue order trait, same comparative models as s05 |
| 9 | `s09_zf_contacts.py` | DNA-contact residues vs scaffold, calibrated on a homologous co-crystal |

```bash
make                  # stages 1-6
make tree             # or one stage
make peint            # stage 7, needs the PEINT checkpoint
make structure        # stage 8
make zf               # stage 9
make provenance       # record versions into results/provenance.json
make verify           # diff against reference/
```

Intermediates land in `data/`, deliverables in `results/`.

### Stage 9 is the one that is not protein-agnostic

Stages 1–8 work on any protein. `s09` works only where the reference has C2H2
zinc fingers matching `C-x(2,4)-C-x(10,14)-H-x(3,5)-H`. It takes DNA contacts
from a homologous co-crystal (1AAY, Zif268) and transfers them by the finger
register, anchored on the second zinc-coordinating cysteine. A different
DNA-binding fold needs its own calibration structure and its own anchor; the
script warns if the register spacing of your protein differs from the
reference's.

---

## Reproducibility

**What is pinned.**

- IQ-TREE to `>=3.1,<4`. Every published number came from 3.1.4, and IQ-TREE 2
  gives different branch lengths and therefore different site rates. The old
  spec said `iqtree>=2.2`, which would have allowed a 2.x build silently.
  It is not pinned to 3.1.4 exactly because bioconda does not package 3.1.4 —
  pinning it would make `conda env create` fail outright. `make verify` covers
  the residual patch-level risk, and `make provenance` records what you used.
- Python dependencies to exact versions in `requirements.txt`.
- `iqtree_seed` in the config. IQ-TREE otherwise picks a seed per run;
  branch-length fitting on a fixed topology is near-deterministic but `+R4`
  free-rate optimisation can settle in different optima.
- **The network-derived inputs are committed**: `data/orthologs.json`,
  `data/P08047.txt`, `data/species.tre`, `data/lineages.json`. This is the real
  pin, and it means stages 2 onward run with no network at all.

**What is not, and cannot easily be.**

- MAFFT and trimAl versions for the published run were never recorded and are
  not recoverable. They are bounded, not pinned, and `make provenance` now
  records the exact versions of every run so this cannot recur.
- `rest.ensembl.org` is the rolling endpoint and its ortholog sets change every
  release. Ensembl keeps only about five releases of the REST archive and those
  have gone offline before, so an archive URL is not a dependable pin — hence
  committing the fetched inputs instead. If an archive for your release is up,
  `ensembl_host:` in the config will use it.
- AlphaFold DB models (stage 8) can be updated in place.

`make provenance` writes `results/provenance.json` with tool versions, package
versions, the Ensembl release it saw, and the git commit — and warns if the
working tree is dirty, because a run from uncommitted code is not reproducible
from the commit alone.

---

## Status

Stages 1–9 run end to end and reproduce the numbers in `NOTES.md` and
`reference/`. Stage 1 has been run against live Ensembl and UniProt and
reproduced an independently seeded ortholog set exactly: 24 taxa, 0 of 24
sequences differing.

Findings, negative results and caveats are in [`NOTES.md`](NOTES.md) — read it
before interpreting any output. Two results there are negative and worth
knowing about in advance: stage 7's region effect is not significant, and
stage 8's order profile is so uniform across species that BM/OU fitting is
degenerate.
