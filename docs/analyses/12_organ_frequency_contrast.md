# Gilo-vs-Shum organ-partitioned frequency contrast at GAME loci (complete)

**Status: complete (2026-09-13).** Per-gene table, per-SNP values, and a seven-item
figure set are on disk. This is the core organ-targeted-domestication result for
Paper 1 (plan Fig 3).

## Question

African eggplant (*Solanum aethiopicum*) was domesticated organ by organ from wild
*S. anguivi*: the Gilo group for its fruit, the Shum group for its leaves. If the
steroidal-glycoalkaloid (GAME) pathway was retuned organ-specifically, GAME loci
should carry allele-frequency divergence between the Gilo and Shum panels beyond
what the genome shows on average — and the divergence should load onto *different*
GAME genes in the two groups (fruit-branch vs leaf-branch), not a single shared
signal. This analysis tests that at the 11 curated GAME/SGT loci.

## Inputs

- **Panel VCF** `results/cluster_pull/variants/reseq.snps.filtered.vcf.gz`
  (54 samples, 15,463,578 biallelic SNPs; mapped to Solaet3 v1.5, chr1–chr12;
  README [09](09_resequencing_variants.md)).
- **Sample → group** `config/reseq_sample_groups.tsv` (derived from the NCBI
  BioSample records for the panel; the "Sample name" field carries the
  Gilo/Shum/Anguivi group prefix + organism). Counts: **Gilo n=21, Shum n=29,
  anguivi n=4** (a 5th wild accession failed panel QC and is absent from the VCF).
- **GAME loci** `results/source_data/GAME_candidate_loci.bed` — 11 GAME/SGT genes,
  gene body ±2 kb flank, Solaet3 coordinates matching the in-repo
  `Saethiopicum_genes.gff3`.

## Method

Per SNP (populations Gilo, Shum, wild anguivi):
- **δ** = |p_Gilo − p_Shum| (alt-allele frequency difference).
- **Hudson/Bhatia F_ST**(Gilo, Shum), allele-based, per-site numerator/denominator
  summed for gene-level ratio-of-sums estimates (unbiased for unequal n).
- **PBS** (population-branch statistic) with anguivi as the wild outgroup, for both
  organs: T = −ln(1 − F_ST); PBS_Gilo = (T_GS + T_Ga − T_Sa)/2 and
  PBS_Shum = (T_GS + T_Sa − T_Ga)/2. This asks *which organ's branch* pulled away
  from wild at each gene — the organ-partition read.

Per SNP a call filter requires ≥50% of alleles called in **both** Gilo and Shum
(`MIN_CALLED=0.5`); anguivi (n=4, 2N≤8) is used for the outgroup branch only where
its frequency is finite.

Per gene: ratio-of-sums gene F_ST(Gilo,Shum), the two PBS branches, mean per-SNP
F_ST, max δ, and the count of SNPs above the **pre-registered detection floor**
(δ ≥ 0.35 **and** F_ST ≥ 0.15).

Inference: each gene's mean per-SNP F_ST is compared to a **genome-wide background
null** of evenly-spaced 5 kb windows (one per 1 Mb across chr1–chr12), keeping
windows with ≥10 called SNPs. Empirical p = (#background windows ≥ gene mean + 1) /
(#windows + 1). Background: **73,935 SNPs → 1,002 windows, median window F_ST =
0.0782**. Multiple testing across the 11 loci: **Holm** (confirmatory) and **BH**
(parallel FDR).

**XP-CLR is deferred.** It needs a genetic/recombination map; none exists for
Solaet3 v1.5, so running it on a bogus uniform map would fabricate a haplotype
signal. Recorded as a limitation rather than run.

## Reproduce

```bash
# analysis (bcftools reached via the hard-coded path in the script)
python scripts/40_organ_frequency_contrast.py
# figures (reads the two tables + the background-null .npy)
python scripts/41_organ_contrast_figures.py
```

## Outputs

- `results/tables/Table_P1_organ_contrast.tsv` — per-gene contrast + stats (11 rows,
  2 comment header lines carrying pop sizes, floor, and background summary).
- `results/source_data/organ_contrast_per_snp.tsv` — 1,123 per-SNP rows
  (chrom, pos, gene, p_gilo, p_shum, p_anguivi, delta, fst_gilo_shum).
- `results/source_data/_bg_win_fst.npy` — the 1,002-value background null (figure input).
- `results/figures/Fig_P1_organ_contrast_{A_genefst,B_pbs_partition,C_delta,
  D_chr7cluster,E_freqtraj,F_null,composite}.{pdf,png}` — seven figures:
  - **A** per-gene F_ST vs genome background band (bars coloured by organ bias).
  - **B** PBS partition — Gilo (fruit) vs Shum (leaf) branch per gene. **Headline.**
  - **C** per-SNP δ per locus with the δ=0.35 floor and above-floor counts.
  - **D** chr7 GAME cluster per-SNP zoom (GAME2/11/6/1 at ~97.4–97.96 Mb).
  - **E** wild→organ allele-frequency shift for the top Gilo- and Shum-biased locus.
  - **F** background null histogram with GAME loci overlaid.
  - **composite** 2×3 laid out in reading order A,B,C / D,E,F (matching the panel
    letters above); panel letters are drawn bold, uppercase, 11 pt per the global
    figure standard, and the per-panel titles carry no embedded letter prefix.
    This is Paper 1 Figure 10 (`submission/paper1/figures/Figure10.{png,pdf}`).

## Result (honest read)

**No single locus survives multiple-testing correction** (lowest empirical p = 0.063
at SGT2; Holm ≥ 0.69; BH ≥ 0.44). With 21+29 samples and a candidate-locus design,
the analysis is not powered to call genome-wide-significant per-gene sweeps — this is
consistent with the pre-registered detection-floor framing.

**The interpretable signal is the organ partition of the PBS branches, not a
significance call.** Divergence at the pathway loads onto different genes in the two
organs:

| Bias | Genes (PBS_Gilo vs PBS_Shum) |
|---|---|
| **Gilo / fruit branch** | SGT2 (0.55 vs −0.08), GAME4 (0.43 vs 0.01), GAME17 (0.22 vs 0.03) |
| **Shum / leaf branch** | GAME1 (0.16 vs 0.24), GAME2 (0.12 vs 0.20), GAME11 (0.10 vs 0.20), GAME7 (−0.01 vs 0.15) |
| **flat / no divergence** | SGT1 (F_ST ≈ 0), GAME18 (F_ST ≈ 0.01) |

SGT2 and GAME4 — the two loci with the highest gene F_ST (0.37, 0.36) — are almost
entirely on the **fruit (Gilo)** branch. The chr7 GAME1/2/11 tandem cluster and GAME7
lean **leaf (Shum)**. The glucosyltransferase SGT1 (chr6 tandem array, the largest
locus at 260 SNPs) shows no Gilo/Shum differentiation at all.

## Caveats

- **Not significance-powered.** Report as descriptive organ partitioning of the
  divergence, anchored to the detection floor — never as a per-gene selective-sweep
  claim. Emphasise the *direction* (which organ's branch), which is robust to the
  small n, over any single p-value.
- **anguivi n=4** (2N ≤ 8) makes the outgroup branch noisy; PBS signs are stable but
  magnitudes are approximate. Do not over-interpret small PBS differences (e.g.
  GAME6, near-tied).
- **Reference bias.** The panel is mapped to the Gilo-type Solaet3 reference; any
  reference-allele mapping bias would, if anything, *depress* Gilo divergence, so the
  fruit-branch signal is conservative.
- **Background null** uses evenly-spaced windows, not a matched-feature control; it
  sets the genome-wide expectation for window-mean F_ST, not a per-gene-length-matched
  null. Empirical p is a locus-vs-genome comparison, adequate for the floor framing.
- **XP-CLR / haplotype-based tests** not run (no genetic map, above).

## Tool versions (pinned)

bcftools 1.24 (htslib 1.24); Python 3.12.3; numpy 2.4.6; scipy 1.17.1
(`false_discovery_control`, BH); matplotlib 3.10.9.

---

## Addendum — genome-wide-baseline-standardized PBS (2026-10-09)

### Why (the identifiability problem)

The raw per-gene PBS_Gilo vs PBS_Shum columns in `Table_P1_organ_contrast.tsv` were
being read as "which organ's branch pulled away from wild". That read is confounded.
The wild outgroup **anguivi (n=4) sits genome-wide *nearer* Shum than Gilo**: over the
background SNP sample the pooled ratio-of-sums F_ST(Shum, anguivi) = **0.0633** is well
below F_ST(Gilo, anguivi) = **0.1463**. Because PBS assigns the shared Gilo–Shum branch
to each organ and then adds its distance to the outgroup, this outgroup asymmetry makes
the **PBS baseline PBS_Gilo >> PBS_Shum everywhere**, independent of any locus-specific
signal. Concretely, the genome-wide **aggregate** PBS (pooled ratio-of-sums over the
background SNPs) is **PBS_Gilo = 0.141 vs PBS_Shum = 0.048 (≈ 2.9 : 1)**, and the
**per-window mean** baseline is **PBS_Gilo = 0.110 vs PBS_Shum = 0.056 (≈ 2.0 : 1)** —
the ~2:1 Gilo-leaning tilt is a fixed property of the three-population topology, not
evidence that fruit loci diverged more. Raw PBS therefore cannot be compared across
branches; a Gilo value of 0.22 and a Shum value of 0.15 are *not* on the same scale.

Fix: standardize each locus's branch PBS **against the genome-wide distribution of that
same branch**, so a branch counts as elevated only when it exceeds its *own* baseline —
never relative to the other branch.

### Window scheme (identical to the script-40 null)

The baseline uses the **same 1,002 background windows** as the empirical-p null above:
evenly-spaced **5 kb windows, one per 1 Mb across chr1–chr12**, keeping windows with
**≥ 10 called SNPs** (Gilo+Shum call filter, `MIN_CALLED = 0.5`; anguivi is *not* in the
window-membership filter, matching script 40). The reproduction is gated by an assertion
that the per-window **mean** Gilo–Shum F_ST reproduces `_bg_win_fst.npy` exactly
(`np.allclose`, 1,002 windows, median 0.0782) before any PBS is computed. Within each of
those windows all **three** pairwise Hudson/Bhatia ratio-of-sums F_ST are then computed
(Gilo–Shum over Gilo+Shum-passing SNPs; Gilo–anguivi and Shum–anguivi over the
Gilo+Shum-passing SNPs that also have a finite anguivi frequency — mirroring the
gene-level `gm & isfinite(pa)` rule).

### PBS formula + clip (identical to per-gene)

Per window, with anguivi as outgroup and the **same clip** as the per-gene code:

```
T(F_ST) = -ln(1 - clip(F_ST, 0, 0.999))
PBS_Gilo = (T_GS + T_Ga - T_Sa) / 2
PBS_Shum = (T_GS + T_Sa - T_Ga) / 2
```

The 1,002 per-window PBS_Gilo and PBS_Shum values are the **genome-wide PBS baseline
distribution** for each branch.

### Baseline distribution (confirm / correct)

The per-window PBS distribution is strongly **right-skewed** (F_ST is clipped at 0 and the
anguivi branch is noisy at the 5 kb / n=4 scale), so the tilt that is obvious in the mean
and the aggregate **does not survive to the median**:

| branch | median | IQR | mean | p90 | aggregate (pooled) |
|---|---|---|---|---|---|
| **PBS_Gilo** | 0.0454 | 0.0096–0.1242 | 0.1100 | 0.4132 | 0.1407 |
| **PBS_Shum** | 0.0473 | 0.0023–0.1008 | 0.0559 | 0.1558 | 0.0479 |

So the "expected ≈ 0.128 Gilo / 0.063 Shum" baseline is **confirmed as the mean /
aggregate** (mean tilt 1.97:1, aggregate tilt 2.94:1, both matching the ~2:1 anguivi
asymmetry), **not** as the median — a point worth keeping explicit in the manuscript, as
the per-window *median* PBS is ≈ 0.045 on both branches and carries no tilt. Because the
standardization below is **percentile-based (non-parametric)**, it is unaffected by this
skew; the branch asymmetry is fully captured by the baseline tails (**Gilo p90 = 0.413
vs Shum p90 = 0.156, ≈ 2.65 : 1**).

### Per-locus standardized PBS

For each locus and branch: **percentile** = fraction of baseline windows the locus PBS
exceeds; **deviation** = locus PBS − baseline median. A branch is called **elevated** when
its locus PBS exceeds **≥ 90 % of baseline windows** (top-decile, pre-specified). The
baseline-referenced **call** is *fruit* if only the Gilo branch is elevated, *leaf* if only
the Shum branch is elevated, else *baseline-level*.

| gene | PBS_Gilo | PBS_Shum | pctl_Gilo | pctl_Shum | call |
|---|---|---|---|---|---|
| SGT2 | 0.547 | −0.081 | **0.956** | 0.031 | **fruit** |
| GAME4 | 0.434 | 0.011 | **0.905** | 0.307 | **fruit** |
| GAME1 | 0.162 | 0.238 | 0.796 | **0.966** | **leaf** |
| GAME2 | 0.120 | 0.204 | 0.744 | **0.951** | **leaf** |
| GAME11 | 0.101 | 0.205 | 0.702 | **0.951** | **leaf** |
| GAME7 | −0.011 | 0.146 | 0.101 | 0.888 | baseline-level¹ |
| GAME17 | 0.219 | 0.031 | 0.849 | 0.417 | **baseline-level** (was fruit) |
| SGT3 | 0.096 | 0.016 | 0.692 | 0.333 | **baseline-level** (was fruit) |
| GAME6 | 0.072 | 0.075 | 0.610 | 0.640 | baseline-level |
| SGT1 | 0.000 | 0.000 | 0.158 | 0.229 | baseline-level |
| GAME18 | 0.016 | −0.006 | 0.308 | 0.191 | baseline-level |

¹ **GAME7 is a borderline leaf case:** PBS_Shum = 0.146 exceeds 88.8 % of baseline
windows, just under the top-decile bar; it is called *leaf* at any threshold ≤ p88.8.
Reported as baseline-level only because p90 was fixed in advance.

### Reclassification vs the raw read (the headline change)

- **SGT2, GAME4 remain robustly fruit** — PBS_Gilo in the top 5–10 % of the Gilo baseline
  (pctl 0.956, 0.905), while their Shum branch is at/below the Shum baseline.
- **GAME1, GAME2, GAME11 remain robustly leaf** — PBS_Shum in the top ~5 % of the Shum
  baseline (pctl 0.95–0.97), *reversing* the baseline Gilo tilt. GAME7 is leaf-leaning but
  sits just below the top decile (note ¹).
- **GAME17 reclassifies fruit → baseline-level.** Its PBS_Gilo = 0.219 looked fruit-like
  on the raw scale, but it is only at the **84.9th percentile** of the Gilo baseline (which
  itself leans high) — i.e. only mildly above a baseline that is high everywhere, not a
  genuine fruit-branch excess.
- **SGT3 reclassifies fruit → baseline-level.** Its PBS_Gilo = 0.096 is actually *below*
  the Gilo baseline median-of-the-tail expectation (69th percentile, dev +0.051 above the
  skewed median but far under p90); on the raw read its positive PBS_Gilo was entirely the
  baseline tilt.

Net: the fruit-branch set tightens from {SGT2, GAME4, GAME17} to **{SGT2, GAME4}**, the
leaf-branch set is {GAME1, GAME2, GAME11 (+ borderline GAME7)}, and SGT3/GAME6/SGT1/GAME18
are baseline-level. The organ-partition story (fruit loci ≠ leaf loci) survives and is in
fact *cleaner* after correction, but two loci that the raw PBS placed on the fruit branch
were artefacts of the outgroup asymmetry.

### Caveat specific to this addition

- The elevation threshold (top decile, p90) is a convention, not a significance test; the
  continuous percentile and deviation are the primary quantities and are reported in the
  table. GAME7 straddles the bar (note ¹). anguivi n=4 still makes every branch length
  noisy — this correction removes the *systematic* baseline tilt but not the per-window
  sampling noise, which is why the per-window baseline is so skewed.

### Reproduce

```bash
# same bcftools path as script 40; env = y1000-xylose (versions below)
python scripts/56_pbs_standardized.py
```

### Outputs

- `results/tables/Table_P1_pbs_standardized.tsv` — per-locus raw PBS, baseline median per
  branch, percentile + deviation per branch, and the baseline-referenced call (11 rows;
  4 comment header lines carry the baseline median/IQR/mean/aggregate and the p90 bars).
- `results/figures/Fig_P1_pbs_standardized.{pdf,png}` — two-panel supplementary figure:
  **(a)** PBS_Gilo (fruit branch), **(b)** PBS_Shum (leaf branch); grey histogram =
  genome-wide baseline distribution; dashed = baseline median, solid = mean, dotted = p90;
  loci overlaid as coloured stems (orange = fruit, blue = leaf, grey = baseline-level),
  shared x-axis so the Gilo-vs-Shum baseline tilt is visible. No figure title (caption
  only); lowercase bold panel letters; sans-serif; Okabe-Ito colourblind-safe.
  Marker heights are for labelling only (not densities).
- `results/source_data/_bg_win_pbs_baseline.npz` — per-window provenance: the three
  pairwise F_ST arrays, both per-window PBS arrays, the per-window mean Gilo–Shum F_ST
  (= `_bg_win_fst.npy`), and the genome-wide aggregate F_ST/PBS scalars.

### Tool versions (this addition, verified in-session 2026-10-09)

bcftools 1.24 (htslib 1.24); Python 3.11.15 (conda env `y1000-xylose`); numpy 2.4.6;
scipy 1.17.1; matplotlib 3.10.9. (numpy/scipy/matplotlib match the pins above; the
interpreter in this env is 3.11.15.)

---

## Reviewer pass — QC, chr10 GAME4 re-anchor, ratio-of-sums null, SnpEff (2026-11-03)

Reviewer-driven re-run of the whole §3.6 contrast. Four changes, all **artifact-level**
(no manuscript prose edited here): (1) per-SNP QC on all 11 loci; (2) GAME4 re-anchored
from the chr8 paralog to the true chr10 ortholog (README [26](26_game4_identity.md),
[21](21_game_selection_scan.md)); (3) the empirical-p null switched to the **ratio-of-sums**
F_ST estimator the figure reports; (4) SnpEff functional-class annotation of the locus SNPs.

### (a) Per-SNP QC — `scripts/60_organ_contrast_qc.py`

Applied to **all 11 loci** (not only chr10): a few artefactual SNPs can manufacture or
inflate any locus F_ST. Per-SNP filters (`bcftools +fill-tags` for ExcHet/HWE; INFO DP/MQ/MQ0F):

- **ExcHet < 1e-6** (collapsed-paralog signature) — the load-bearing filter for a P450 family.
- **DP** outside [0.25×, 2.0×] the pooled locus-SNP median (median = 1091; keep 273–2182).
- **MQ < 40** or **MQ0F > 0.10**. NOTE: this caller VCF retains average MQ and the MQ0
  fraction, **not** the per-read MAPQ distribution, so the reviewer's "fraction of reads with
  MAPQ < 20" is **approximated** by (MQ<40 OR MQ0F>0.10). Documented substitution.

Per-locus removals (`Table_P1_organ_qc_per_locus.tsv`): of 1,397 locus SNPs, **384 fail (1,013
pass)**. ExcHet removes almost nothing (1 SNP, GAME7) — importantly **GAME4 chr10 has zero
ExcHet failures**, confirming the true ortholog is not paralog-collapsed. The depth filter
dominates; MQ nukes **SGT1 (88/260, 53% removed)** and GAME17 (56%) — both sit in low
mapping-quality regions, a reviewer-relevant caveat. GAME4: 52/391 removed (13%, all depth).

**Sample QC.** Per-sample heterozygosity (genome-wide, thinned VCF, `bcftools stats`) is
uniform across all 54 samples (0.419–0.424, no outlier) — no contamination/mislabel flagged.
**ADMIXTURE** (K=2,3; `admixture --cv` on 102,959 LD-thinned SNPs; plink-converted) confirms
the group labels: at K=2 Gilo (74% cluster-2) and Shum (76% cluster-1) separate into
reciprocal clusters; wild anguivi sits intermediate (the known baseline tilt that
standardised PBS corrects). No sample is mislabeled.

### (b) Recompute at chr10, QC-filtered — `scripts/40,53,56`

Scripts 40/53/56 now exclude the QC-fail SNP set (`organ_qc_fail_positions.tsv`) from the
locus tallies; the genome-wide background windows are unaffected (fail positions lie only
within loci). The GAME4 locus window is the corrected chr10 gene body ±2 kb
(chr10:77,050,248–77,060,843, Solaet3_10g021600). **Empirical-p estimator change:** the
per-gene statistic and its background null now both use the **ratio-of-sums** Hudson/Bhatia
F_ST (sum(num)/sum(den)); previously the gene used ratio-of-sums but the empirical p compared
a window-**mean** of per-SNP F_ST. The 1,002-window background scheme is unchanged; script 56's
validation gate was updated to the ratio-of-sums windows and passes (median window F_ST 0.117,
was 0.078 under the mean estimator).

### (c) SnpEff functional class — `scripts/61_organ_snpeff_tabulate.py`

Custom **SnpEff 4.3t** Solaet3 GFF3 DB (built from `Saethiopicum.fasta` + `_genes.gff3`).
Among high-δ SNPs (δ ≥ 0.35) the differentiation is **overwhelmingly regulatory-annotated,
not coding**: SGT2 25 high-δ = 1 missense + 13 upstream(≤2 kb) + 11 intron; the chr7 leaf
cluster (GAME1/2/11) is mostly upstream/promoter; GAME4 chr10 = 2 missense + 1 UTR + 3
upstream + 15 intron. Full table `Table_P1_organ_snpeff_perlocus.tsv`, per-SNP
`organ_snpeff_per_snp.tsv`.

### (d),(e) Figure + tables

Fig 7 rebuilt (`scripts/41`): panels **a and f use ratio-of-sums F_ST**, the empirical p is on
that same statistic, the **SGT2 asterisk is removed** (significance keyed to BH-FDR, which no
locus passes), and the panel-e leaf exemplar is a **chr7-cluster gene (GAME11), not GAME7**.
Table 5 = `Table_P1_organ_contrast.tsv` (regenerated); P1S5 = `..._P1S5_organ_contrast_per_snp.tsv`
refreshed to the QC-pass chr10 per-SNP set (1,013 SNPs).

### The pivotal result — GAME4 organ signal was the chr8 paralog

| locus | F_ST old(chr8)→new(chr10,QC) | emp-p old→new | matched-null old→new |
|---|---|---|---|
| **GAME4** | **0.359 → 0.140** | 0.200 → **0.417** | **0.085 → 0.449** |
| SGT2 | 0.373 → 0.365 | 0.063 → 0.083 | 0.078 → 0.086 |
| GAME17 | 0.221 → 0.284 | 0.299 → 0.149 | 0.206 → 0.136 |
| SGT1 | ~0 (flat) | 0.98 → 0.95 | 1.0 → 0.94 |

The manuscript's "GAME4 F_ST 0.36, second-strongest fruit-branch shift, matched-null p 0.085"
was entirely the **chr8 transposed paralog**. The true chr10 GAME4 shows **no organ-frequency
differentiation** (F_ST 0.14, emp-p 0.42, matched-null 0.45, PBS baseline-level on both
branches — not a fruit-branch locus). SGT2 remains the strongest fruit-branch candidate but
clears neither correction nor the matched null. **Nothing survives multiple-testing
correction** (BH ≥ 0.36).

### Caveat / pending

`scripts/53` also emits a **coding-burden null** that reads the §3.7 macrocarpon substitution
table (`Table_P1_lead_enzyme_variants.tsv`), which is **still chr8** (GAME4 = 14 subs). That
sub-output is **stale** pending the §3.7 outgroup re-polarisation (deferred). The §3.6
F_ST/PBS/matched-null F_ST results above are current and chr10-correct.

### Tool versions (pinned)

bcftools 1.x (`eggplant-phase1`); ADMIXTURE 1.3.0 (`miniconda3/bin`); plink 1.90
(`phylo_env`); SnpEff 4.3t (custom Solaet3 GFF3 DB); matplotlib 3.4.3 (figures). Panel VCF
`reseq.snps.filtered.vcf.gz` (54 samples, 15,463,578 SNPs); thinned VCF
`reseq.thinned_maf05_10kb.vcf.gz` (102,959 SNPs).

---

## Reviewer pass 2 — partition null (M4), SnpEff enrichment test, ADMIXTURE report (2026-11-03)

Three follow-ups demanded before the organ partition could be called more than descriptive.

### M4 — gene-level organ-partition null (`scripts/62_gene_level_partition_null.py`)

Asks whether the GAME units load onto one organ branch more often than random background
genes. Unit = gene body ±2 kb; the **chr7 GAME1/2/6/11 block is collapsed to one unit**
(union of the four windows, 213 SNPs); **GAME7 (18.5 Mb from the cluster) and GAME17 (88 Mb)
are independent units**. Background = 2,833 random genes (of 38,754 post-exclusion;
body ±2 kb, excluding ±100 kb of any GAME locus), QC-filtered identically, run through the
same ratio-of-sums F_ST → PBS → standardisation. "Loads cleanly" = one branch PBS > genome
p90, the other < genome median (p90 Gilo 0.413 / Shum 0.156; median 0.045 / 0.047).

Observed GAME units loading cleanly: **2 of 8** — SGT2 (fruit; Gilo 0.526, Shum −0.072) and
GAME7 (leaf; Shum 0.174, Gilo −0.018). The chr7 cluster loads leaf-ward (Shum 0.180 > p90)
but its Gilo branch (0.107) is not below median, so it does not meet the strict clean rule;
GAME17, GAME4 and the rest are baseline-level. Null (10,000 matched-SNP-count draws from the
background pool): **mean 0.64 clean units, p95 = 2; empirical P = 0.129**. Background clean
fraction 9.5 %. **The organ partition is not enriched at the GAME pathway beyond random genes
(P ≈ 0.13) — descriptive, not a significant enrichment.** `Table_P1_partition_null.tsv`,
`Table_P1_partition_null_summary.tsv`.

### SnpEff non-coding enrichment test (`scripts/63_snpeff_enrichment.py`)

"Mostly non-coding" is only meaningful as a comparison, because a gene-body ±2 kb window is
mostly non-coding anyway. Per-locus and pooled 2×2 Fisher (non-coding vs coding) × (high-δ vs
not): **POOLED non-coding fraction 0.881 among high-δ vs 0.911 among all QC SNPs, OR 0.69,
p = 0.91** — high-δ SNPs are **not** enriched for non-coding. Only SGT2 trends that way
(0.960 vs 0.868, OR 6.5, p = 0.069, n.s.); GAME7's apparent signal is a single downstream
haplotype block (all 14 high-δ SNPs downstream). **Conclusion: "regulatory-annotated" is not
supported; the non-coding majority reflects window composition, not enrichment.**
`Table_P1_snpeff_enrichment.tsv`.

### ADMIXTURE group-label check (`Table_P1_admixture_labelcheck.tsv`)

ADMIXTURE K=2,3 (102,959 LD-thinned SNPs; CV K2 = 0.807). K=2: Gilo 74 % cluster-2, Shum 76 %
cluster-1 — reciprocal clusters; wild anguivi intermediate (54/46). **40/50 cultivated samples'
majority cluster matches their Gilo/Shum label** (10 show intermediate/admixed ancestry —
continuous structure from one wild progenitor, not discrete mislabelling). K=3: Gilo forms its
own cluster (68 %); Shum splits and shares a cluster with anguivi (the known Shum–wild
proximity / baseline tilt). The organ labels are genuine genetic groups; no sample is grossly
mislabelled.

**Net §3.6 verdict:** on the true chr10 GAME4 the organ signal is gone; SGT2 (fruit) and the
chr7 cluster (leaf) remain as **descriptive** branch-associated candidates that clear neither
multiple-testing correction, the matched null, nor the gene-level partition null (P 0.13); and
the differentiation is not non-coding-enriched. The group labels are sound.
