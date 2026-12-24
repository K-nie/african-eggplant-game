# Power analyses (job 4)

Two questions. (4a) If the *S. aethiopicum* (or *S. macrocarpon*) branch had elevated dN/dS, how often
would the per-family BUSTED and RELAX tests used in Table 6 have detected it, given the real trees,
branch lengths and alignment lengths? (4b) For each of the nine organ-contrast loci, how large would the
gene-level Gilo–Shum F<sub>ST</sub> have to be for the SNP-count-matched null to call it significant after
correction across the nine loci?

## 4b — minimum significant F<sub>ST</sub> (complete)

**Script:** `scripts/power_fst_mde.py` (imports the helper functions of
`scripts/53_organ_contrast_matched_nulls.py`; same seed 20260921, same gene order and RNG call
sequence, same per-SNP QC exclusion, 10,000 contiguous n_snp runs inside 60-kb background windows
every 3 Mb, full 50-accession panel: Gilo n = 21, Shum n = 29).
**Self-check:** the reproduced empirical p equals `results/tables/Table_P1_organ_contrast_matchednull.tsv`
for all 9 loci (the script asserts this).
**Rule:** empirical p = (#null ≥ F + 1)/(N + 1), N = 10,000. Script 53 reports both Holm and BH. With the
other 8 loci held at their observed p (all ≥ 0.0787), each procedure admits a locus only at
p ≤ 0.00550 = 55/10,001, the largest attainable p at or below 0.05/9 (computed by stepping through every
attainable p, not assumed), i.e. #null ≥ F ≤ 54; the minimum significant F is the 55th-largest null value
(F must strictly exceed it).
**Output:** `fst_min_detectable.tsv`.

| locus | SNPs | observed F<sub>ST</sub> | empirical p | null median | min F<sub>ST</sub>, Holm (p ≤ 0.0055) | min F<sub>ST</sub>, BH (p ≤ 0.0055) | min F<sub>ST</sub>, uncorrected (p ≤ 0.05) |
|---|---|---|---|---|---|---|---|
| GAME1 | 38 | 0.318 | 0.1153 | 0.119 | > 0.510 | > 0.510 | > 0.407 |
| GAME2 | 47 | 0.269 | 0.1491 | 0.117 | > 0.504 | > 0.504 | > 0.402 |
| GAME11 | 51 | 0.271 | 0.1481 | 0.117 | > 0.508 | > 0.508 | > 0.401 |
| SGT2 | 53 | 0.365 | 0.0787 | 0.117 | > 0.498 | > 0.498 | > 0.401 |
| GAME6 | 77 | 0.167 | 0.3338 | 0.119 | > 0.497 | > 0.497 | > 0.401 |
| GAME7 | 90 | 0.145 | 0.4144 | 0.121 | > 0.494 | > 0.494 | > 0.396 |
| SGT3 | 118 | 0.104 | 0.5503 | 0.122 | > 0.497 | > 0.497 | > 0.402 |
| SGT1 | 122 | 0.001 | 0.9401 | 0.121 | > 0.497 | > 0.497 | > 0.402 |
| GAME4 | 339 | 0.140 | 0.4412 | 0.124 | > 0.486 | > 0.486 | > 0.399 |

The minimum significant F<sub>ST</sub> is 0.486–0.510 after correction at every locus and 0.396–0.407 uncorrected, almost independent of SNP count (38–339). Each null draw is a contiguous run inside one 60-kb window, so added SNPs in LD carry little independent information and the null's spread barely narrows with k. No observed locus F<sub>ST</sub> (maximum 0.365, SGT2) reaches even the uncorrected bound.


## 4a — codon-test power by simulation

**Question.** If the *S. aethiopicum* (or *S. macrocarpon*) terminal branch had dN/dS raised to 2, 5 or 10× the
background, how often would the per-family BUSTED and RELAX tests of Table 6 reject at α = 0.05, given each family's
real tree, branch lengths, alignment length and substitution parameters?

**Simulator.** `SimulateMG94.bf` from veg/hyphy-analyses, commit `21d0d5b028` (2026-01-05), vendored unchanged in
`scripts/vendor/hyphy-analyses_SimulateMG94_21d0d5b028/`, run with HyPhy 2.5.101. Checked before use: it simulates
MG94 + GTR codon data on a tree with branch lengths, takes positional base frequencies from an alignment file (CF3x4),
and assigns a separate ω to labelled branch groups (`--branch-variation partitioned`). It was used as published; the
numpy simulator drafted earlier was discarded with its 38 replicates.

**Fitted parameters (per family, from the real Table 6 fits).**
- Topology and MG94xREV branch lengths: the real RELAX fit (`results/game_selection/_pathway/<FAM>/<FAM>.RELAX.json`;
  GAME7 = corrected 3-taxon rerun). 3-taxon trees are simulated as the unrooted star the fits use.
- Nucleotide exchangeabilities AC, AT, CG, CT, GT (AG = 1): the Nucleotide GTR fit, which the MG94xREV fit holds fixed.
- Codon frequencies: `--base-frequencies <real codon alignment>` + `--frequency-estimator CF3x4` (HyPhy harvests the
  positional nucleotide counts and applies CF3x4, as BUSTED and RELAX do).
- Background ω (ω_bg): the all-branch MG94xREV ω of the real BUSTED fit.
- Sites: the real codon count. Constant rates across sites (`--site-variation constant`).

**Raising dN/dS on one branch only.** The `partitioned` module sets β = ω·α and rescales each branch to its given
total length L = α(S + ωN), where S and N are the α and β coefficients of HyPhy's own branch-length expression
(read per family from a probe run, `scripts/power_hyphy_params.py` → `family_sn.json`; N/S = 2.42–3.12). Raising ω at a
fixed L would lower dS. The target branch is therefore labelled `{Test}` with ω = m·ω_bg and given length
L·(S + m·ω_bg·N)/(S + ω_bg·N): its dS stays at the fitted value and only dN rises. Every other branch keeps ω_bg and
its fitted length.

**Design.** Cells per family: null (ω_bg on every branch) and target ∈ {*S. aethiopicum*, *S. macrocarpon*} ×
m ∈ {2, 5, 10}; 20 replicates per cell, seed per replicate = f(family, target, m, replicate) (`seed_of` in
`scripts/power_hyphy_run.py`). A target branch with fitted length 0 carries no substitutions, so raising its ω changes
nothing; those cells equal the null by construction and were not simulated. Tests per replicate exactly as in Table 6:
BUSTED `--srv Yes` on the unlabelled tree, RELAX `--test Test` on the {Test} = aethiopicum + macrocarpon tree, HyPhy
`CPU=1`, `ENV=TOLERATE_NUMERICAL_ERRORS=1`. Rejection = p < 0.05; 95% CIs exact (Clopper–Pearson).

**Run.** GLBRC HTCondor, `cluster/offload_20261207/power.sub` (pilot cluster 155029, 2 jobs; main 155031, 182 jobs;
1 CPU, 2 GB each; `requirements = has_avx2`, because the conda HyPhy build raises "Illegal instruction" on the
x86-64-v2 nodes). 920 replicates; every job log records HyPhy 2.5.101 (Linux), Python 3.10.22, numpy 1.26.4, AVX2
present. BUSTED returned a p-value for 920/920 replicates, RELAX for 918/920 (2 failed fits, counted, not imputed).
**Unit check:** the BUSTED refit tree length over the simulated input tree length has a median of 0.93–1.07 in every
cell, so the simulated branch lengths are on the same scale as the fits (no conversion factor).

**Results** (`Table_power_codon.tsv`; rejections / valid replicates, α = 0.05):

| family | ω_bg | aeth branch length | mac branch length | null BUSTED | null RELAX | mac ×2 BUSTED / RELAX | mac ×5 BUSTED / RELAX | mac ×10 BUSTED / RELAX | aeth ×2 / ×5 / ×10 RELAX |
|---|---|---|---|---|---|---|---|---|---|
| GAME1 | 0.382 | 0.00000 | 0.01775 | 0/20 | 2/20 | 0/20 / 9/20 | 0/20 / 17/20 | 0/20 / 14/20 | — |
| GAME2 | 0.390 | 0.00000 | 0.00365 | 0/20 | 0/20 | 0/20 / 4/20 | 0/20 / 9/20 | 0/20 / 17/20 | — |
| GAME4 | 2.039 | 0.00000 | 0.02530 | 5/20 | 0/20 | 20/20 / 1/20 | 20/20 / 0/20 | 20/20 / 1/19 | — |
| GAME6 | 0.252 | 0.00000 | 0.00525 | 0/20 | 1/20 | 0/20 / 3/20 | 0/20 / 11/20 | 0/20 / 18/20 | — |
| GAME7 | 0.583 | 0.00000 | 0.01854 | 0/20 | 0/20 | 1/20 / 0/20 | 18/20 / 1/20 | 20/20 / 0/19 | — |
| GAME11 | 0.150 | 0.00000 | 0.00096 | 0/20 | 0/20 | 0/20 / 0/20 | 0/20 / 3/20 | 1/20 / 14/20 | — |
| GAME18 | 0.163 | 0.00000 | 0.01339 | 0/20 | 0/20 | 0/20 / 0/20 | 0/20 / 0/20 | 4/20 / 0/20 | — |
| SGT1 | 0.289 | 0.00000 | 0.00269 | 0/20 | 1/20 | 0/20 / 2/20 | 0/20 / 14/20 | 0/20 / 17/20 | — |
| SGT2 | 0.441 | 0.00054 | 0.00112 | 0/20 | 1/20 | 0/20 / 0/20 | 1/20 / 6/20 | 0/20 / 9/20 | 1/20 / 2/20 / 3/20 |
| SGT3 | 0.394 | 0.00102 | 0.00308 | 0/20 | 1/20 | 0/20 / 2/20 | 0/20 / 13/20 | 0/20 / 9/20 | 2/20 / 6/20 / 7/20 |

- **The *S. aethiopicum* branch.** Its fitted length is 0 in 8 of 10 families and 0.0005 (SGT2) and 0.0010 (SGT3)
  substitutions per site in the other two (about 1.1 and 2.0 expected substitutions across the whole alignment). With the
  fitted lengths, raising dN/dS on that branch cannot be detected: in SGT2 RELAX rejects 1, 2, 3 of 20 at ×2, ×5,
  ×10 and BUSTED 0/20 throughout; in SGT3 RELAX 2, 6, 7 of 20 and BUSTED 0/20. The test results for this branch in
  Table 6 carry no information about selection on it in either direction.
- **The *S. macrocarpon* branch.** RELAX detects a raised dN/dS when the branch is long enough: at ×10 it rejects in
  9–18 of 20 replicates for GAME1, GAME2, GAME6, GAME11, SGT1, SGT2 and SGT3, but in 0–1 of 20 for GAME4, GAME7 and
  GAME18 (3-taxon trees, where the {Test} set is two of three branches and RELAX has no internal reference). BUSTED
  rejects only where m·ω_bg reaches well above 1 on a long branch (GAME7 ×5 18/20, ×10 20/20; GAME4 all
  multipliers 20/20) and stays at 0–4/20 elsewhere, because BUSTED tests for ω > 1 and m·ω_bg stays below 1 in most
  cells (ω_bg 0.15–0.58).
- **Per-family columns in `Table_power_codon.tsv`:** n_taxa, the fitted *S. aethiopicum* and *S. macrocarpon*
  branch lengths, the expected substitutions on the *S. aethiopicum* branch (length × 3 × codons: 0 in eight
  families, 1.06 in SGT2, 2.05 in SGT3) and the observed codon differences between *S. aethiopicum* and its sister
  *S. anguivi* in the real alignment (0 in seven families; GAME4 0 synonymous / 2 non-synonymous; SGT2 1 / 1;
  SGT3 2 / 0). These counts bound what any test can see on the *S. aethiopicum* branch.
- **GAME4 background ω = 2.04.** The GAME4 alignment (`results/game_selection/_pathway/GAME4/GAME4.codon.fasta`) holds
  the **chr10 copy** (Solaet3_10g021600; its CDS is identical to the aligned sequence apart from the stop codon), *S.
  anguivi* and *S. macrocarpon*: 3 taxa, 482 codons (1,446 nt), no gaps. Fitted MG94xREV branch lengths:
  *S. aethiopicum* 0 (not estimated; 1e-6 in the nucleotide fit), *S. anguivi* 0.00138, *S. macrocarpon* 0.02528.
  Codon differences: *S. aethiopicum* vs *S. anguivi* 0 synonymous / 2 non-synonymous; vs *S. macrocarpon* 5 / 29;
  *S. anguivi* vs *S. macrocarpon* 5 / 31. BUSTED unconstrained ω classes (weight): 0 (0.445), 0 (0.178), 6.86
  (0.377); constrained model ω3 = 1; LRT 2.11, p = 0.174. ω_bg = 2.04 therefore rests almost entirely on the
  *S. macrocarpon* branch, where 5 synonymous against ~30 non-synonymous codon differences give a dS near the floor of
  what 482 codons can measure. The *S. aethiopicum* branch is zero, and the *S. anguivi* branch near-zero, so neither
  contributes. The value is the ratio of two small counts, not evidence of positive selection (BUSTED p = 0.17).
- **Null cells.** RELAX rejects in 0–2/20 null replicates per family (pooled 6/200 = 3.0%), consistent with α = 0.05.
  BUSTED rejects 0/20 in nine families. GAME4 is the exception at 5/20: its fitted ω_bg is 2.04, so its 'null' has
  ω > 1 on every branch, and BUSTED rejecting there is a correct detection, not a false positive.
- **Rates are not monotone in m in some cells** (e.g. GAME1 *S. macrocarpon* RELAX 17/20 at ×5, 14/20 at ×10). With 20
  replicates per cell the CIs are wide (±~0.2) and these differences sit within them; RELAX also tests a shift in the
  ω distribution between Test and Reference sets rather than ω on one branch, so its power need not rise
  monotonically.


## Versions
4b: Python 3.12.3 (miniconda base), numpy, scipy (`scipy.stats`, `false_discovery_control`), bcftools (eggplant-phase1).
4a: HyPhy 2.5.101 (simulation and tests; cluster env `eggplant_offload`, Linux build; parameter probe on the Mac with
the eggplant-phase1 osx build, same version), SimulateMG94 @ hyphy-analyses `21d0d5b028`, Python 3.10.22 + numpy
1.26.4 on the cluster, scipy 1.17.1 for the Clopper–Pearson intervals (`scripts/power_hyphy_summary.py`).

## Caveats
- 4a simulates constant rates across sites; BUSTED was run with `--srv Yes` as in Table 6, so the simulated data are
  simpler than the model the test fits. This does not bias the rejection rates upward.
- 20 replicates per cell resolve large differences only (CI half-width up to ~0.22).
- The *S. aethiopicum* result is a property of the fitted branch lengths, i.e. of the data: the fitted *S. aethiopicum*
  and *S. anguivi* terminal branches are both 0 in 7 of 10 families (GAME1, GAME2, GAME6, GAME7, GAME11, GAME18,
  SGT1), so the two sequences are identical or nearly so in these genes. A design that sets the branch to an assumed non-zero
  length would answer a different, hypothetical question and was not run.

## Reproduce 4a
```
python scripts/power_codon_params.py            # family_params.json from the real fits
python scripts/power_hyphy_params.py            # family_sn.json: S, N, omega_bg per family (HyPhy probe)
python cluster/offload_20261207/make_power_jobs.py   # power_jobs.txt (184 jobs)
condor_submit jobs_file=power_jobs.txt cluster/offload_20261207/power.sub   # -> hyphy_sims/*.jsonl
python scripts/power_hyphy_summary.py           # Table_power_codon.tsv
```

## Release 3.0.0

GAME17 and GAME18 have no ortholog in the four genomes (`results/game17_18_orthology/`). The GAME18 rows were removed from `Table_power_codon.tsv`, which now matches Supplemental Table S29, and the GAME18 simulations are not distributed.
