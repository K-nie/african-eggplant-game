# Label-sensitivity of the Gilo–Shum contrast (40 label-concordant accessions)

All Gilo–Shum organ contrasts rest on BioSample Gilo/Shum labels. ADMIXTURE at K=2 calls
10 of the 50 cultivated accessions label-discordant (their majority K=2 cluster does not
match their BioSample label). This re-runs the 11-locus Gilo–Shum FST, both PBS branches,
the matched-null p, and the baseline-standardized elevated/background call on ONLY the 40
label-concordant accessions, through the identical full-panel code path, filters and seed.
Run 2026-12-03. Analysis only; manuscript untouched.

## The 40/10 split (K=2 label concordance)

- Q matrix: `results/source_data/thin.2.Q` (ADMIXTURE K=2 on `reseq.thinned_maf05_10kb.vcf.gz`,
  102,959 LD-thinned SNPs). Row order = that VCF's sample order (`bcftools query -l`).
  cluster1 = Shum cluster, cluster2 = Gilo cluster (from `Table_P1_admixture_labelcheck.tsv`).
- **Rule (majority cluster):** a cultivated accession is *concordant* if its majority K=2
  cluster (Q > 0.5) matches its BioSample label. This reproduces the labelcheck's "40/50".
  (A stricter own-cluster Q ≥ 0.8 "confident" rule would drop many concordant accessions too
  — e.g. most Gilo sit at own-Q 0.5–0.8 — and is NOT what "label matches K=2 assignment" means;
  the majority rule is used.)
- **40 kept** = Gilo 19 + Shum 21 + anguivi 4 (anguivi, the wild outgroup, is never filtered).
- **10 dropped** (discordant), BioSample — name — label — Q_shum(c1)/Q_gilo(c2) — majority:
  - SAMN10986256 Gilo-SOL-29 gilo 1.000/0.000 shum
  - SAMN10986273 Gilo-SOL-62 gilo 0.700/0.300 shum
  - SAMN10986278 Shum-SOL-10 shum 0.214/0.786 gilo
  - SAMN10986281 Shum-SOL-13 shum 0.341/0.659 gilo
  - SAMN10986282 Shum-SOL-16 shum 0.486/0.514 gilo
  - SAMN10986283 Shum-SOL-17 shum 0.469/0.531 gilo
  - SAMN10986299 Shum-SOL-48 shum 0.470/0.530 gilo
  - SAMN10986300 Shum-SOL-50 shum 0.387/0.613 gilo
  - SAMN10986302 Shum-SOL-55 shum 0.473/0.527 gilo
  - SAMN10986309 Shum-SOL-70 shum 0.473/0.527 gilo

  Group file: `groups_40.tsv` (subset of `config/reseq_sample_groups.tsv`).

## Code path (identical to full panel; only the group file and output paths changed)

- `scripts/s40_40acc.py` ← copy of `scripts/40_organ_frequency_contrast.py`: Hudson/Bhatia
  ratio-of-sums gene FST(Gilo,Shum); PBS from the three pops (Gilo, Shum, anguivi-outgroup),
  T = −ln(1−clip(FST,0,0.999)), PBS_Gilo=(T_GS+T_Ga−T_Sa)/2, PBS_Shum=(T_GS+T_Sa−T_Ga)/2;
  background-window empirical p (1 window / 1 Mb, 5 kb, ≥10 SNPs). Same per-SNP QC fail list
  (`organ_qc_fail_positions.tsv`), same MIN_CALLED=0.5, same DELTA/FST floors.
- `scripts/s56_40acc.py` ← copy of `scripts/56_pbs_standardized.py`: per-window PBS baseline
  over the 40-panel background windows (validated against the 40-panel `_bg_win_fst_40.npy`);
  a branch is **elevated** if the locus PBS exceeds ≥ 90% (p90) of that branch's baseline
  windows; call = fruit (Gilo elevated) / leaf (Shum elevated) / baseline-level.
- `scripts/s53_40acc.py` ← copy of `scripts/53_organ_contrast_matched_nulls.py`: SNP-count-
  matched null = 10,000 contiguous runs of n_snp genome-wide SNPs, ratio-of-sums FST,
  **seed = 20260921** (unchanged).

Run order: `s40_40acc.py` → `s56_40acc.py` → `s53_40acc.py`.

The only edits in the three copies are the `GROUPS` path (→ `groups_40.tsv`) and the output
paths (→ this folder). No estimator, filter, threshold or seed was changed.

## Results (full 50-acc vs 40-acc; 11 loci)

- `label_sensitivity_11loci.csv` — per locus: FST, both PBS branches, background emp_p,
  matched-null emp_p, call, and elevated/background status, full vs 40.
- 40-panel background sharpens (background median Gilo–Shum window FST 0.1168 → 0.2044;
  baseline p90 PBS_Shum 0.1558 → 0.3350), because the dropped accessions were mostly
  Shum-labelled but Gilo-clustering.

**Status changes (elevated ↔ background), using the same p90 baseline rule:**
- **SGT2 (chr9): fruit-elevated in BOTH panels** (pctl_Gilo 0.946 → 0.972). Unchanged.
  Matched-null p 0.0857 → 0.0621 (still the lowest; not significant after correction in either).
- **GAME1, GAME2, GAME7, GAME11 (chromosome-7 cluster): leaf-elevated → baseline-level.**
  Their PBS_Shum percentiles fall below p90 on the 40-panel (the Shum baseline rose faster
  than the loci), and their matched-null p rise to 0.31–0.42. These four flip elevated→background.
- GAME17 and GAME6 (chr7), GAME4, SGT3, GAME18, SGT1: baseline-level in both panels (no change).

So on the label-concordant panel the only locus that stays elevated is SGT2 (fruit branch);
the four chromosome-7 leaf-branch loci do not survive the label filter.

## Outputs

`Table_organ_contrast_40.tsv`, `Table_pbs_standardized_40.tsv`, `Table_matchednull_40.tsv`,
`organ_contrast_per_snp_40.tsv`, `_bg_win_fst_40.npy`, `_bg_win_pbs_baseline_40.npz`,
`Table_coding_burden_null_40.tsv` (panel-independent; regenerated as a side-effect of s53),
`Fig_pbs_standardized_40.{pdf,png}`, `Fig_matched_nulls_40.{pdf,png}`, `label_sensitivity_11loci.csv`.

## Caveats

- The matched-null draws differ between panels even at the same seed because the genome-wide
  SNP pool differs; this is expected ("same seed, same code").
- anguivi stays at n=4 (never label-filtered); PBS inherits its wide CI.
- The call is baseline-referenced, so loci can drop from "elevated" even though their raw FST
  rises, because the genome-wide baseline rises more.

## Tool versions

bcftools 1.24 · Python 3.12.3 · numpy 2.4.6 · scipy 1.17.1 · ADMIXTURE K=2 Q from upstream (`thin.2.Q`).
