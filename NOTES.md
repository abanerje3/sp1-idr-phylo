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
- PEINT (Koehl & Prillo et al. 2026, doi:10.1038/s41586-026-11370-1) as an
  alignment-free null model. Checkpoints: Zenodo 10.5281/zenodo.23315010.
  `PeintTransformerVanilla` with `use_flash=False` runs CPU-only; training used
  `--max_seq_len 1022`, so Sp1 at 785 aa fits whole. Full tree simulation needs a GPU.
