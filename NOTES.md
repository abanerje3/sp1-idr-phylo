# Notes, findings and caveats

## Design decisions that cost something to rediscover

**The DNA-binding domain is useless as a phylogenetic scaffold.** Robinson-Foulds
distance to the accepted species tree, 24 taxa, max 42: DBD alone (194 columns)
RF = 34, recovering 3 of 14 accepted clades. Trimmed full-length (733 columns)
RF = 6, recovering 12 of 14. The zinc fingers are simultaneously too conserved
to resolve shallow nodes (mammalian branches collapse to zero) and too saturated
at depth. The alignable IDR core carries the signal.

**Don't infer the tree from the protein at all.** Even the good tree misplaces
the coelacanth and pulls the elephant shark toward *Drosophila*, which sits on
branches above 1.4 substitutions per site. The pipeline therefore fits branch
lengths onto a fixed, accepted topology. The gene tree remains useful as a QC
instrument — it is what flagged the spotted gar.

**Isoform selection is a bigger confound than paralogy.** Compara's orthology is
clean (182 of 192 one-to-one; only SP2/SP3/SP4 as paralogues). But for macaque
and cow, Ensembl's canonical transcript is an 845-aa form using a different 5'
exon, while UniProt carries 786-aa forms (H9ZCQ3, A0JNC9) matching human
residue-for-residue at the N-terminus. Taken at face value that would have
appeared as a 60-residue IDR extension arising independently in two lineages.
Check N-terminal homology to the reference before trusting any length-based
comparison.

**Coefficient of variation does not predict phylogenetic constraint.** Ranking
traits by CV predicted the wrong answer: glycine ranked among the loosest traits
by CV yet gives by far the strongest OU signal. Raw dispersion and constraint
are different quantities; fit the models.

**NCBI Taxonomy reproduces the hand-curated topology exactly.** The tree that
`src/taxonomy.py` builds for these 24 species has Robinson-Foulds distance 0
to the topology that was written by hand and validated against the gene tree.
So the scaffold does not need curating per protein. NCBI leaves one node
unresolved here (Eutheria, 3 children: Boreoeutheria, Afrotheria, Xenarthra);
the code resolves polytomies arbitrarily and prints which ones, because
IQ-TREE's -te needs a bifurcating tree. Set `species_tree` to impose a
published topology where that matters.

**The UniProt feature table reproduces the hand-written region partition.**
Same 13 blocks, same boundaries bar one (UniProt's Repressor domain ends at 82;
the hand version used the Disordered annotation's 93). Two rules were needed:
a REGION spanning more than one folded unit is a binding annotation rather than
a structural block, and must not relabel the linkers between domains (the
VZV IE62-binding region, 619-785, otherwise renames all three inter-finger
linkers); and generic notes such as "Disordered" add nothing to a partition of
a protein that is mostly disordered.

## Caveats on current results

- **The scaffold tree is not ultrametric** (root-to-tip 0.25 to 1.61, 6.5x).
  Every OU alpha and phylogenetic half-life is **per substitution, not per unit
  time**. Calibrating against TimeTree is the obvious next step, and the rank
  order of constraint could shift when it is done.
- **Glycine's OU fit is near-degenerate.** White noise beats BM for glycine by
  ~10 log-likelihood units and the fitted alpha is ~88 (half-life 0.008
  subs/site). Read that as "glycine retains almost no phylogenetic memory",
  not as strong stabilizing selection. Aromatic content is the cleanest genuine
  OU result: BM beats white noise AND OU beats BM.
- **Conserved phosphosites may be hitchhiking.** The nine annotated phosphosites
  in or beside the zinc fingers sit at rates of 0.19-0.24; the six in the IDR run
  0.8-1.7. But the conserved ones lie inside a domain conserved for DNA binding,
  so this does not show they are selected *as* phosphosites.
- **Ragged 5' annotations.** Elephant, wallaby, mouse lemur and gar have
  incomplete N-termini and no UniProt entry to repair them. The three sites with
  rate above 4 are reference positions 1-3 at 63-79% occupancy — artifact, not
  biology.
- **Spotted gar** carries the tree's longest branch (1.02 subs/site) and an
  anomalous C2H2 count. Flagged, not dropped; re-annotate before relying on it.

## Main result so far

Transactivation domain A (146-251) is under near-zinc-finger-level constraint
(mean site rate 0.636 against a protein mean of 0.852) while transactivation
domain B (261-495) is not (0.952); Mann-Whitney p = 3.3e-5. UniProt annotates
both identically as Gln-rich transactivation domains.

The slowest 20-residue window of the whole IDR is **166-190, mean rate 0.244** —
below ZF1 (0.386) and comparable to ZF3 (0.292). It contains a 12-residue run
invariant across all 24 gnathostomes:

```
170  N I Q Y Q V I P Q F Q T  181
183  D G Q Q L Q                188
```

Outside the DNA-binding domain this is the longest invariant run in Sp1. Its
aromatic and hydrophobic content, against a Gln-rich background, is what you
would expect of a short linear motif rather than a bulk compositional property —
and aromatic content gave the cleanest OU signal of the seven traits tested.

As method validation, the rate scan independently recovers the annotated 9aaTAD
motif (462-470, rate 0.405) as a conservation island inside otherwise fast TAD B.

## PEINT as a generic-evolution null: tried, does not work at this resolution

`s07_peint.py` scores every ortholog pair under PEINT (Koehl & Prillo et al.
2026, doi:10.1038/s41586-026-11370-1) and asks, per residue, whether the real
descendant is more conserved than a generic model of protein evolution expects:
`excess = H - nll`, the model's own entropy minus the surprise of the residue
that is actually there. The idea was to supply the baseline that both the s04
rate ladder and the s05 BM/OU comparison lack — the thing Singleton & Eisen
(2024, doi:10.1371/journal.pcbi.1012028) name as the limitation of BM/OU on IDR
features and propose a generative null for.

**It does not produce a region signal.** Region identity explains 2.1% of the
per-site excess variance (eta^2 = 0.021, permuted 95th pct 0.027, p = 0.16).
The per-region differences in `results/peint_region_constraint.csv` are within
what random region labels produce on the same positions, so that table is
descriptive only. The rank correlation against the s04 rate ladder is +0.40, and
the disagreement is concentrated where s04 is most obviously right: C2H2-type 2
and C2H2-type 1, the DNA-binding core, come out 13th and 10th of 13 on PEINT,
i.e. least constrained.

Three things were learned that are worth keeping even though the result is
negative.

**PEINT's t is the same unit as the fitted branch lengths.** Both are expected
substitutions per site, so patristic distance passes through with no
calibration. Checked two ways: copying the ancestor costs 0.028 nats at t->0,
and for a fixed pair the likelihood over t bottoms out near the tree's own
distance (mouse, tree 0.043, argmin 0.05; zebrafish, tree 1.436, argmin 1.00).
The surface is flat, though -- 0.05 to 0.11 nats across the whole grid -- so t
is weakly identified and nothing here is sensitive to getting it exact.

**Raw excess cannot be pooled across pairs.** Its correlation with the s04 rate
runs from +0.30 at near-identity to -0.29 at t = 0.83. Where the sequences are
nearly the same, nll collapses to zero and excess degenerates into H, which
tracks variability rather than constraint. H and -nll are each stably signed
over the whole range; only their difference moves with t. Hence `t_min` and the
within-pair standardisation.

**The first version of this analysis had over-confident intervals.** Bootstrapping
the 440 scored directions gave intervals roughly three times too tight, because
those directions are 24 taxa in all pairings on one tree and are nowhere near
independent. Resampling taxa instead widened every interval and moved three
regions across zero. The same mistake is easy to make anywhere in this pipeline
that treats pairs as replicates.

The mechanism behind the zinc-finger result is **not** established. The obvious
guess -- that ESM2 knows C2H2 domains so well that there is no headroom for
excess -- is refuted by the data: Spearman(mean H, mean z) = -0.396 across
regions, the wrong sign, and C2H2-type 3 (H = 0.311, z = +0.69) and C2H2-type 1
(H = 0.420, z = -0.40) sit on opposite sides despite similar entropy.

What this argues for is the generative route rather than the scoring shortcut:
sampling descendants from p(y|x,t) and comparing the observed region statistics
against that distribution, which is the full Singleton & Eisen hybrid and needs
a GPU. Scoring was the cheap substitute, and the cheap substitute does not
answer the question.

Reproducing: `make peint DEVICE=cpu`, ~25 min for 440 forward passes on two
cores. Per-direction scores are appended to `data/peint_scores.jsonl` as the run
goes, so `--resume` continues after an interruption and re-aggregation is
seconds. `src/_cherryml_stub.py` exists because PEINT declares cherryml, whose
ete3 dependency has no wheel for recent Pythons; nothing on the scoring path
calls it.

## Structure: the order profile is invariant, and that is as far as it goes

`s08_structure.py` takes AlphaFold DB models for the orthologs, reads per-residue
pLDDT, projects it onto reference coordinates through the alignment, standardises
within each ortholog, and feeds per-region means into the s05 BM/OU machinery.
The usual structural comparison does not apply here: 87.3% of the reference model
is below pLDDT 50, so superposing ortholog models and reporting RMSD would be a
confident number about coordinates that are not a structure.

22 of the 24 orthologs have a UniProt accession and a model; armadillo and wallaby
have neither. **All 22 model sequences matched the ortholog sequence exactly**, so
no residue numbering is displaced -- worth stating, since a model is built from
its UniProt sequence, which need not be the one this pipeline aligned.

**The profile does not change.** Between-species SD of the region order score is
0.04 to 0.59, against 3.54 z units separating the regions from each other -- about
eighteen-fold. Per position, the SD across 22 taxa has a median of 3.63 pLDDT
units on a range of 24.4 to 90.9. Every species has the same architecture:
disordered through the N-terminal two thirds, ordered across the zinc fingers.

**So the comparative fit has nothing to work on, and must not be reported.** Alpha
ran to an optimiser bound in 9 of 13 regions (upper bound in 8, lower in 1), which
means OU had degenerated into white noise or into Brownian motion and the "best
model" was an artefact of the search range. Both s05 and s08 now detect a bound
hit and label the row `degenerate` instead of naming a winner. s05's own alphas
were checked after this came up and are all interior, 0.068 to 88.5, so the
composition-trait results above stand.

**What residual variation there is tracks level, not phylogeny.** Spearman between
a region's mean order and its between-species SD is +0.82: disordered regions sit
near a pLDDT floor around 25-35 with no room to vary, folded regions sit at 80-90
with headroom. The zinc fingers have the largest between-species spread for that
reason, not a biological one.

**The caveat that matters most.** pLDDT is computed from the sequence and its MSA,
so on a protein whose sequence is conserved a conserved pLDDT profile is close to
tautological. This analysis cannot separate "the order architecture is under
constraint" from "the predictor saw similar sequences and said similar things".
The attempted way round -- looking for regions where sequence diverged but the
profile did not -- fails on the heteroscedasticity above, since profile variance
is set by the mean level rather than by divergence.

What would carry real information instead: the zinc fingers have experimental
structures (PDB 1SP1, 1SP2, 1VA1-3, 6PV0-2), so the DNA-contact positions of each
recognition helix (-1, +2, +3, +6) can be tested directly against the s04 rates,
asking whether the specificity-determining residues are the invariant ones. That
is a structural annotation the current partition cannot express, since it treats
each finger as one block, and it bears on the one anomaly three methods agree on:
C2H2-type 2 is the fastest of the three fingers by rate (0.574), the least
constrained of 13 regions by s07, and as ordered as the other two by pLDDT.

A separate negative worth recording: the invariant island at 166-190 has *lower*
pLDDT than the rest of the IDR (28.2 vs 33.4, Mann-Whitney p = 1.8e-07), so it is
not a MoRF or any other locally structured element. Whatever makes it invariant,
AlphaFold does not see transient structure there, and a linear-motif search (ELM,
PROSITE) is the better next step than anything structural.

Reproducing: `python src/s08_structure.py`, about a minute once the models are
cached in `data/alphafold/`.

## Not yet done

- TimeTree calibration, so rates can be stated per unit time. `src/taxonomy.py`
  already resolves every species against NCBI, so the taxids needed for a
  TimeTree lookup are cached in `data/lineages.json`
- Ancestral sequence reconstruction, to localise changes to branches rather than
  averaging rates over the tree
- Whether 166-190 matches a known linear motif, and how far outside gnathostomes
  it persists
- Per-sub-region traits rather than one block for the whole IDR
- Phylogenetic PCA; the seven traits are not independent
- PEINT as a *generative* null: sample descendants from p(y|x,t) along the tree
  and compare the observed per-region statistics, and the s05 composition
  traits, against that distribution. This is what the scoring route above was
  standing in for, and the reason to do it. Autoregressive decoding is ~785
  steps per sampled sequence, so a 200-replicate null is hours on CPU and wants
  a GPU. Checkpoints: Zenodo 10.5281/zenodo.23315010 (`peint.ckpt` is the 230 MB
  file; the 5.4 GB archive is mostly ESM-C and VEP variants)
- A statistic that separates constraint from model familiarity. `excess` does
  not, and what does is an open question. s07 now logs per-site `nll` and `H`
  separately as well as their difference, so a replacement can be tested
  without rescoring -- but the `data/peint_scores.jsonl` from the run described
  above predates that change and holds `excess` only, so the first run of the
  new statistic costs the full 25 minutes once

## s09: are the DNA-contacting residues the conserved ones?

Sp1's three C2H2 fingers differ in rate (ZF1 0.400, ZF2 0.574, ZF3 0.304), and
ZF2 was the odd one out in all three earlier analyses — fastest by IQ-TREE rate,
least constrained of 13 regions by PEINT (s07), and as ordered as the others by
pLDDT (s08, 83.8). This stage asks whether the difference is at the DNA
interface or elsewhere in the fold.

**There is no Sp1-DNA structure.** All eight PDB entries for P08047 are NMR
structures of isolated single fingers with no DNA (1SP1, 1SP2, 1VA1-1VA3,
6PV0-6PV2), so the contacts cannot be read off Sp1's own coordinates. They are
taken instead from 1AAY, Zif268 bound to DNA at 1.6 A (Elrod-Erickson, Rould,
Nekludova & Pabo, Structure 1996), and transferred by the zinc-finger register.

**The transfer is exact, not approximate.** The anchor is the second
zinc-coordinating cysteine, found by regex (`C.{2,4}C.{10,14}H.{3,5}H`) rather
than assumed. The spacing from that cysteine to the first histidine is 13
residues in all six fingers -- Zif268's three and Sp1's three -- and every DNA
contact falls inside that span, so positions correspond one to one. Zif268's
fingers differ among themselves in the C-x(2,4)-C spacer (F1 x4, F2 and F3 x2)
but not in the C2-to-H1 span, which is why the anchor is the second cysteine
and not the first. The script warns if a future target's spacing differs.

27 residues of chain A lie within 4.0 A of DNA. Expressed as offsets from the
anchor, four of them recur in all three Zif268 fingers (+2, +6, +8, +9); twelve
occur in at least one. Transferred to Sp1 the core four are K635/K639/S641/H642,
K665/R669/D671/E672 and K693/R697/D699/H700 -- the classic GC-box recognition
chemistry, which is a sanity check on the transfer rather than a result.

### Result

73 of the 83 finger positions have a rate. By structural role:

| class      | n  | mean rate | invariant | p vs scaffold |
|------------|----|-----------|-----------|---------------|
| Zn ligand  | 12 | 0.261     | 58%       | **0.010**     |
| interface  | 31 | 0.346     | 48%       | 0.051         |
| scaffold   | 30 | 0.582     | 30%       | --            |

The ordering is monotonic in both rate and invariant fraction and matches what
structural biology predicts. The zinc ligands are a built-in positive control:
they are the positions we already know must be conserved, and the method
recovers them at p = 0.010 without being told which they are. That is what
makes the interface trend credible -- but the interface test itself is
**p = 0.051, not significant**, and with 31 positions against 30 it has little
power.

### The ZF2 anomaly: a scaffold effect, not an interface effect

| class      | ZF2   | ZF1 + ZF3 | ratio | p     |
|------------|-------|-----------|-------|-------|
| Zn ligand  | 0.256 | 0.263     | 0.97x | 0.549 |
| interface  | 0.424 | 0.309     | 1.38x | 0.036 |
| scaffold   | 0.825 | 0.442     | 1.87x | 0.014 |

ZF2's zinc coordination is as constrained as the other two fingers'; its
elevated rate sits in the scaffold, and in panel a those fast scaffold
positions are concentrated at offsets -6 to 0, the beta-hairpin between the two
cysteines rather than the recognition helix. So ZF2 is not losing DNA-binding
function -- the reading head and the zinc site are intact and the framework
around them is freer. This also explains why s07 and s08 disagreed about ZF2:
PEINT scores the whole region and so sees the fast scaffold, while pLDDT
measures order, which the scaffold retains while substituting.

### Caveats

- **Two groupings were tested.** The stricter core set (contacts in all three
  Zif268 fingers, n = 12) gives p = 0.195; the union (any finger, n = 31) gives
  p = 0.051. Both orderings agree, but 0.051 is the better of two cuts and
  should be read as such.
- 4 A contacts include backbone-phosphate contacts, not only base-specific
  ones, so "interface" is wider than "specificity-determining".
- Zif268 and Sp1 read different sequences (GCGTGGGCG vs the GC-box). The
  transfer is of *positions*, which are homologous; the residue identities at
  those positions are not expected to match, and do not.
- The per-finger comparisons are 4, 10 and 11 positions per cell.

### Not applicable to other proteins

s01-s08 are protein-agnostic. s09 is not: it works only where the reference
protein has C2H2 fingers matching the regex. A different DNA-binding fold needs
its own co-crystal and its own anchor. `data/pdb/1aay.cif` is a cache; s09
re-fetches it from RCSB on first run.


## Every IDR, not just the first (2026-12-23)

Until now the pipeline took one folded span and called everything before it
"the IDR". For a protein with one domain near the C-terminus that is right; for
anything else it silently studied a fraction of the disorder. MeCP2 was the
clearest loss: its folded core is the MBD at 90-162, so s05 fitted the 89
residues N-terminal to it and ignored the TRD and the C-terminal tail, 324
residues that are most of what the protein is.

`uniprot.folded_spans` now returns every folded feature as its own unit (merging
units under 10 aa apart, which is why PHF14's PHD-1 and its pre-PHD finger stay
one block), and `uniprot.idr_spans` takes the complement: every stretch between
and around them of at least `qc.min_idr_len` residues, default 30. s05 fits each
IDR separately and adds a pooled row; `traits.csv` and `model_comparison.csv`
gained a leading `idr` column.

What it changed:

| protein | IDRs before | IDRs now |
|---|---|---|
| SP1   | 1-625 | 1-625, **709-785** |
| PHF14 | 1-318 | 1-318, **500-724**, **780-867** |
| MECP2 | 1-89  | 1-89, **163-486** |
| TCF20 | 1-1828 | 1-1828 (unchanged; its only IDR over 30 aa) |

Sp1's 1-625 numbers are bit-identical to the frozen reference, so the change is
purely additive and the earlier conclusions stand. The reference was regenerated
to carry the new rows.

Two findings the old model could not reach. PHF14's slowest 25-aa IDR window is
570-594 (rate 0.117), inside the inter-PHD linker at 500-724, which beats
anything in the N-terminal region the pipeline used to be limited to. And every
trait of that linker comes back `degenerate (lower bound)`: its composition
barely varies across 23 taxa, so the OU likelihood surface is flat in alpha.
That is a real result, not a fitting failure, but it means the linker's
constraint should be read off the rates, not off an OU half-life.

One caution. MeCP2's new C-term IDR rests on the same alignment whose 12/22
taxa are flagged for the e1/e2 isoform split, so treat its fits as the least
trustworthy of the four until `isoform_overrides` is filled in.

s05 no longer exits when one taxon is too short to cover an IDR. It warns and
drops that IDR when more than 25% of taxa cover under 30% of the reference
span. The old hard exit is what stopped the first PHF14 run at s04.
