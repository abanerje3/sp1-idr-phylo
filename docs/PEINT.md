# Stage 7 — PEINT

`s07_peint.py` asks whether a region is conserved *beyond what a generic model
of protein evolution expects*. Everything else in the pipeline measures
conservation against a substitution matrix; this measures it against a
transformer trained on protein evolution.

**Read this before you spend a day on it: the Sp1 result was negative.** Region
identity explains 2.1% of the variance in per-site excess conservation
(η² = 0.0212, permuted 95th percentile 0.0271, p = 0.157), and the two zinc
fingers rank 10th and 13th of 13 regions — least constrained, which is not
credible. Rank correlation with the IQ-TREE rates is +0.401. The stage is kept
because the machinery is sound and the generative null (below) is the test
worth running; the scoring statistic on its own is not a substitute for it.

## What it computes

For an ordered pair of orthologs (x → y) separated by patristic distance `t`,
PEINT gives `p(y | x, t)` autoregressively. Per residue:

```
nll_i     = -log p(y_i | y_<i, x, t)      what the model was surprised by
H_i       = -Σ p log p                     how uncertain it was
excess_i  = H_i - nll_i                    conserved beyond expectation
```

Scores are standardised within each pair, which removes divergence as a
nuisance parameter, then averaged per site over all scored directions.

Scoring is **teacher-forced**: one forward pass per ordered pair, not 785
autoregressive steps. Generation is the expensive path and is not used.

## Install

The core environment does not include this. On top of it:

```bash
pip install -r requirements-peint.txt
```

Then the checkpoint, which is **5.4 GB** and not on PyPI:

```bash
# Zenodo 10.5281/zenodo.23315010
mkdir -p model_checkpoints
curl -L -o model_checkpoints/peint.ckpt.zst <URL from the Zenodo record>
python -c "
import zstandard, pathlib
d = zstandard.ZstdDecompressor()
with open('model_checkpoints/peint.ckpt.zst','rb') as i, \
     open('model_checkpoints/peint.ckpt','wb') as o:
    d.copy_stream(i, o)
"
```

`model_checkpoints/` is gitignored. Point `peint.checkpoint` in the config
elsewhere if you keep it on shared storage.

### Three things that will bite you

1. **`cherryml` cannot be installed.** PEINT imports it, but `cherryml 0.1.3`
   depends on `ete3`, which has no wheel for Python ≥ 3.12 and fails to build.
   `src/_cherryml_stub.py` registers stub modules for `cherryml` and its
   submodules so `import peint` succeeds. The stubs **raise** rather than
   returning something harmless, so if a future change puts cherryml on the
   live scoring path you get a loud failure, not a quiet wrong number. Nothing
   in the scoring path touches it today.

2. **`biotite` is an undeclared dependency.** It is absent from PEINT's
   `pyproject.toml` but imported at runtime; without it the first forward pass
   dies with `ModuleNotFoundError`. It is in `requirements-peint.txt`.

3. **Precision changes the answer.** `PeintTransformerVanilla` returns fp32
   logits. The Flash-attention variants autocast to bfloat16, which upstream's
   own README puts at roughly 0.1 nats/site. The statistic here is a
   *difference* of two quantities in nats, so that is not a rounding detail.
   `build_model()` prints the loaded class name — check it says
   `PeintTransformerVanilla` before trusting a number.

## Run

```bash
make peint-selftest     # ~2 min, no checkpoint-quality assumptions
make peint              # 440 forward passes, ~24 min on 2 CPU cores
```

CPU is fine. A GPU helps but is not needed for a protein this size.

The run appends to `data/peint_scores.jsonl` as it goes and `--resume` picks up
where it stopped, so an interrupted run costs minutes, not the whole thing.

### What `--selftest` actually checks

Two things, and it is worth knowing what they mean because the first is
counterintuitive:

- **NLL against `t`.** NLL does *not* rise monotonically with `t`. The
  sequences are fixed, so varying `t` asks which divergence time best explains
  them, and NLL is *minimised* near the truth. The test is that the argmin
  tracks tree distance: argmins of 0.05 / 0.10 / 1.00 against patristic
  distances of 0.043 / 0.308 / 1.436. The surface is flat (0.049–0.115 nats
  across the grid), so `t` is only weakly identified — do not over-read it.
- **Coordinate projection**, on the most diverged in-window pair at its own
  `t`. An earlier version scored human–mouse at a fabricated `t = 0.3` when
  their real distance is 0.043, which tested a pair the analysis excludes at a
  time it never encounters.

## Calibration

PEINT's `t` is normalised to 1 expected substitution per site, the same unit as
the fitted branch lengths, so patristic distance is passed through unchanged.
Self-likelihood at `t → 0` is 0.0280 nats, as it should be.

Of 276 species pairs the median distance is 0.356, against a training median of
0.38 — the set sits in the model's trained regime. The window `[t_min, t_max] =
[0.05, 2.5]` keeps 220 pairs: below 0.05 the descendant is nearly identical to
the ancestor and there is nothing to be surprised by (those 53 pairs are mostly
primates), above 2.5 is past anything in training.

## The test actually worth running

Score-based excess conservation compares a real descendant against the model's
expectation at one point. The stronger test is **generative**: sample many
descendants from `p(y | x, t)`, build an empirical null distribution of
per-site conservation, and ask where the real ortholog falls. That needs a GPU
(generation is 785 sequential steps per sample, against one forward pass for
scoring) and is not implemented here.

Singleton & Eisen 2024 ([10.1371/journal.pcbi.1012028](https://doi.org/10.1371/journal.pcbi.1012028))
run the BM/OU-on-IDR-features method of `s05` at proteome scale and name this
generative null as future work, so it is open ground rather than a gap in this
pipeline.
