# Structural consequences of lead-enzyme substitutions (macrocarpon route)

> **SUPERSEDED — the ΔΔG stability claim was dropped from the final Paper 1.** The
> two-predictor ΔΔG / ThermoMPNN stability result described below is not reported in the
> manuscript. Only the raw predictor **logs**
> (`results/source_data/leadenz/ddg/*.{pmpnn,thermompnn}.log`) are excluded from this
> archive. The ΔΔG **score tables** (`ddg/*.tsv`), the AlphaFold **folds** (`fold/`) and
> the substructure renders (`struct/`) are retained, because downstream structural
> scripts that **are** part of Paper 1 reuse them — `72_structural_variant_mapping_v2.py`
> (heavy-atom distance mapping) reads `fold/`, and `46_substitution_structure.py` /
> `47_substitution_composite.py` / `48_struct_pdf_export.py` read `struct/`.

**Status: complete (2026-09-13). All three parts done — focal-species ΔΔG documented
as empty (part 1), local characterization run (part 2), cluster AlphaFold + two-
predictor ΔΔG scored on all four fold targets (part 3).** This is the plan Fig 4
"structural ΔΔG on lead enzymes" element for Paper 1. It has three parts, run together
because the focal domestication makes a naïve ΔΔG design empty (see part 1).

## Question

Where an independent *Solanum* domestication reworked a GAME enzyme through
protein-coding change, do those substitutions plausibly alter the folded enzyme —
i.e. are they at conserved sites, physicochemically severe, and predicted to shift
folding stability (ΔΔG)?

## Part 1 — why ΔΔG on the FOCAL species is empty (documented, not run)

The focal domestication (*S. aethiopicum*, Gilo/Shum) is **coding-invariant at GAME**:
its GAME orthologs are essentially identical to wild *anguivi* (0–2 aa/family; see
README [13](13_threeway_convergence.md)). A domestication ΔΔG contrast needs
domestication-associated amino-acid substitutions to score; the focal species supplies
almost none. So a ΔΔG analysis *on aethiopicum* has no substrate — this is a real
biological finding (the aethiopicum signal is allele-frequency / regulatory, README
[12](12_organ_frequency_contrast.md)), not a gap. The only domestication-associated
coding substitutions available in the pathway ortholog set lie on the **independent
*S. macrocarpon* branch**, so the structural analysis is scoped there.

## Part 2 — local sequence-level characterization (complete)

Extract every macrocarpon-branch substitution at each GAME/SGT family from the
Fitch reconstruction, map each to the **aethiopicum WT (ungapped) residue position**,
and score:

- **Grantham distance** (1974) — physicochemical severity of the WT→macrocarpon swap
  (composition/polarity/volume; radical ≥ 100).
- **wild_conserved** — whether the WT residue is shared by BOTH wild taxa (*anguivi*
  AND *torvum*); a change at a site conserved across the wild background is the more
  likely to matter functionally.

### Inputs
- `results/game_selection/_pathway/<FAM>/<FAM>.pep.aln.faa` — per-family single-copy
  protein ortholog alignments (MAFFT), 4 taxa (aeth, anguivi, mac, torvum); **GAME18
  has 3 taxa** (no torvum).

### Reproduce
```bash
python scripts/43_lead_enzyme_variants.py
```

### Outputs
- `results/tables/Table_P1_lead_enzyme_variants.tsv` — per substitution: family,
  wt_pos, wt_res, mut_res, grantham, wild_conserved.
- `results/source_data/leadenz/<FAM>.WT.fasta` — aethiopicum WT scaffold (folded in
  part 3).
- `results/source_data/leadenz/<FAM>.mutations.txt` — predictor-ready `<WT><pos><MUT>`.
- `results/source_data/leadenz/fold_targets.txt` — top-N families to fold.
- `results/figures/Fig_P1_lead_enzyme_variants.{pdf,png}` — per-enzyme substitution
  count (split by conservation) + Grantham severity strip.

### Result
- **40** macrocarpon-branch substitutions across **9** families; SGT2 carries none.
- Per-family burden: GAME4 = 14, GAME1 = 6, GAME7 = 5, GAME2 = 4, GAME6 = 3,
  GAME18 = 3, SGT3 = 3, GAME11 = 1, SGT1 = 1.
- **29 / 40** fall at wild-conserved sites; **7 / 40** are radical (Grantham ≥ 100):
  GAME4 C13F (204.5) and Y112S (143.1), GAME1 C515H (173.8) and P283R (102.7), GAME7
  S69Y (143.1) and A136E (106.7), GAME18 A188D (125.7).
- **GAME4** again leads — highest burden (14) and two radical changes on the CYP88B1
  P450 — consistent with its locus-level triangulation (README 13).

### Caveat (GAME18 count)
GAME18 has no outgroup, so its macrocarpon branch cannot be polarised against an
ancestor; script 43 counts it descriptively via star-topology parsimony (min-state
ancestor). GAME18 is reported here for completeness but is **not** a fold target and
does not enter the cluster ΔΔG job. This matches README 13, which excludes GAME18 from
the polarised branch test.

## Part 3 — cluster AlphaFold + two-predictor ΔΔG (running)

Fold the WT scaffold of the top-N-by-burden fold targets, then score each
macrocarpon substitution's folding-stability effect with **two independent
open-source predictors** so no single method's bias drives the call.

Fold targets (top 4 by burden): **GAME4, GAME1, GAME7, GAME2**.

### Stage 1 — structure (GPU)
localColabFold / AlphaFold2 monomer fold of each `<FAM>.WT.fasta` (5 models, 3
recycles, amber-relaxed, ranked by pLDDT). Same the cluster ColabFold install validated for
the NLR structures (README [11](11_nlr_lrr_selection.md); binary
`$HOME/localcolabfold/colabfold-conda/bin/colabfold_batch`, remote MMseqs2 MSA,
`LD_LIBRARY_PATH` GLIBCXX fix).
```bash
# on the HTCondor cluster
condor_submit cluster/game_alphafold.sub     # queues FAM from fold_targets.txt
```
Output: `game/ddg/fold/<FAM>/*_relaxed_rank_001*.pdb` + pLDDT/PAE.

### Stage 2 — ΔΔG (CPU)
Two independent, **structure-based, MSA-free** predictors on the WT structure +
mutation list, merged onto one destabilising-positive sign:
- **ThermoMPNN** (Dieckhaus et al. 2024, PNAS) — stability-SUPERVISED GNN on
  ProteinMPNN embeddings; emits ΔΔG in kcal/mol (> 0 = destabilising). Run as a full
  site-saturation scan on the WT scaffold; filtered to our substitutions at merge.
- **ProteinMPNN zero-shot LLR** (Dauparas et al. 2022, *Science*) — the vanilla
  ProteinMPNN structure-conditioned log-likelihood ratio, `logP(mut) − logP(wt)` at
  the mutated position. ProteinMPNN is trained for sequence recovery, **NOT** on any
  stability data, so it carries no stability-dataset leakage; reported as
  `pmpnn_destab = −LLR` (> 0 = the substitution is disfavoured given the fold).

Both reuse the ProteinMPNN implementation + weights bundled in the ThermoMPNN repo, so
Stage 2 needs no MSA database and no hhblits (DDGun3D was dropped for this reason — its
sequence-profile term hard-requires hhblits + the ~25 GB uniclust30 DB).

Confident structural call (`both_destab = 1`): ThermoMPNN ΔΔG ≥ 1 kcal/mol AND
ProteinMPNN `pmpnn_destab` ≥ 2 nats (≈ mutant 7× less probable than WT).
```bash
# on the HTCondor cluster, after Stage 1 lands
condor_submit cluster/game_ddg.sub
```
Predictor scripts: ThermoMPNN `analysis/custom_inference.py` (site-saturation);
`scripts/proteinmpnn_zeroshot.py` (LLR). Merge: `scripts/game_ddg_merge.py` →
`game/ddg/scores/<FAM>.ddg.tsv` (family, mutation, ddg_thermompnn, pmpnn_destab,
both_destab).

### Combine + figure (local)
Pull the four per-family `.ddg.tsv` tables and the relaxed rank-001 PDBs back from the
cluster, then join the ΔΔG scores to the Grantham severity + wild-site conservation
(part 2) and the mean CA pLDDT of each WT scaffold (read from the PDB B-factor column):
```bash
python scripts/44_lead_enzyme_ddg_combine.py
```
Outputs: `results/tables/Table_P1_lead_enzyme_ddg.tsv` (per substitution: family,
mutation, grantham, wild_conserved, ddg_thermompnn, pmpnn_destab, both_destab,
mean_plddt) and `results/figures/Fig_P1_lead_enzyme_ddg.{pdf,png}` (panel A two-
predictor agreement scatter with the two threshold lines; panel B per-family WT-
scaffold fold confidence).

### Result (part 3)
- All four WT scaffolds fold at high confidence: mean CA pLDDT **GAME7 93.7, GAME2
  90.3, GAME4 89.0, GAME1 81.7** — every fold well above the 70 pLDDT usable-model
  line, so the ΔΔG scores rest on trustworthy structures.
- **29** macrocarpon substitutions were scored by both predictors (GAME4 14, GAME1 6,
  GAME7 5, GAME2 4); WT-residue mismatch was 0 across all families, confirming the
  1-based↔0-based position mapping between the fold scaffold and each predictor.
- **Exactly one** substitution is destabilising by BOTH predictors: **GAME2 P324S**
  (ThermoMPNN ΔΔG +1.22 kcal/mol AND ProteinMPNN pmpnn_destab +4.84 nats ≈ mutant ~127×
  less probable than WT given the fold), at a wild-conserved site (Grantham 73.4). No
  substitution on GAME4, GAME1, or GAME7 clears both thresholds.
- Most substitutions are mild by both predictors (both predictors ≈ 0), including the
  radical Grantham changes: GAME4 C13F (Grantham 204.5) scores ThermoMPNN −0.11 /
  pmpnn −1.50, and GAME4 Y112S (143.1) scores +0.19 / −0.42 — physicochemically
  severe swaps that the fold nonetheless tolerates, i.e. Grantham severity does not
  track predicted folding-stability effect here.
- Honest read: the macrocarpon lead-enzyme substitutions are **mostly folding-
  stability-neutral** on the WT scaffold, with GAME2 P324S the single confident
  structural-consequence candidate. Per the caveats below, this is a folding proxy —
  it does not measure catalysis or substrate specificity, and says nothing about the
  coding-invariant focal aethiopicum domestication.

### Why two predictors
ΔΔG predictors disagree substantially method-to-method and many are anti-symmetry-
biased or trained on overlapping ThermoMutDB/S2648/Megascale data. Requiring agreement
between one stability-SUPERVISED method (ThermoMPNN) and one stability-UNSUPERVISED
structural method (ProteinMPNN zero-shot) guards against a single method's systematic
error and against stability-data leakage. We report the ΔΔG as **supporting structural
context** for the macrocarpon route, not as a functional assay.

## Honest framing (mandatory)
- ΔΔG here characterizes the **macrocarpon** route only. It says nothing about the
  focal aethiopicum domestication, which is coding-invariant (part 1).
- ΔΔG is a folding-stability proxy, **not** a catalytic-activity or substrate-
  specificity measurement. A destabilising or conserved-site change is a candidate
  for functional consequence, to be tested biochemically — not evidence of altered
  glycoalkaloid output.
- No per-accession metabolite data exist for the sequenced material (project
  guardrail); structural predictions are not linked to measured bitterness.

## Tool versions (pinned)
Python 3.12.3 (local, script 43); numpy 2.4.6; matplotlib 3.10.9. Grantham distances
from Grantham (1974). Cluster: localColabFold / AlphaFold2 (ColabFold, remote MMseqs2
MSA); ThermoMPNN (Kuhlman-Lab, thermoMPNN_default.pt) + ProteinMPNN vanilla
v_48_020 zero-shot (both via the ThermoMPNN repo). ddg env: python 3.10, torch (CPU)
at the HTCondor cluster `$HOME/envs/ddg`. Predictor commits/weights pinned at run
time in `game/ddg/scores/*.log`.
