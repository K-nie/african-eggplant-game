# Genome-wide population-structure / kinship control (complete)

**Status: complete (2026-09-21).** LD-thinned genome-wide PCA + VanRaden kinship on the
54 resequenced accessions, plus genome-wide baseline pairwise F_ST. Answers the
reviewer question of whether the Gilo/Shum/wild grouping used in the organ contrast
(README [12](12_organ_frequency_contrast.md)) is a genuine genetic partition or a
cryptic-structure artifact.

## Question

The organ contrast assigns 54 accessions to Gilo (fruit, n=21), Shum (leaf, n=29),
and wild anguivi (n=4), then reads F_ST/PBS between them. Two things must hold for that
to be meaningful: (a) Gilo and Shum should be real genetic clusters, not arbitrary
labels over one panmictic pool; (b) there should not be strong hidden sub-structure
*within* a group that could manufacture between-group differentiation. This checks both
on genome-wide data, independent of the GAME loci.

## Method

- **Input SNPs**: `reseq.snps.filtered.vcf.gz` filtered to MAF ≥ 0.05 and
  F_MISSING ≤ 0.2, then LD-thinned to one SNP per 10 kb with `bcftools +prune`
  (`-w 10000bp -n 1`) → **`reseq.thinned_maf05_10kb.vcf.gz`, 102,959 SNPs**.
- **PCA**: alt-dosage matrix (54 × 102,959), residual missing dosages mean-imputed,
  EIGENSTRAT normalisation (centre, scale by √(2p(1−p))), PCs via SVD.
- **Kinship**: VanRaden GRM, G = MMᵀ / Σ2p(1−p), M = dosage − 2p.
- **Grouping-vs-structure statistic**: η² of group label on PC1–PC3 (fraction of each
  PC's variance that falls between the three groups).
- **Genome-wide baseline F_ST**: Bhatia/Hudson ratio-of-sums over all thinned SNPs for
  each population pair — the genome-wide expectation the candidate-locus F_ST sits on.

## Reproduce

```bash
# thinned VCF (once):
bcftools view -e 'F_MISSING>0.2' -q 0.05:minor \
  results/cluster_pull/variants/reseq.snps.filtered.vcf.gz -Ou \
  | bcftools +prune -w 10000bp -n 1 \
  -Oz -o results/cluster_pull/variants/reseq.thinned_maf05_10kb.vcf.gz
bcftools index results/cluster_pull/variants/reseq.thinned_maf05_10kb.vcf.gz
# structure analysis:
python scripts/52_population_structure.py
```

## Outputs

- `results/tables/Table_P1_structure_pca.tsv` — per-sample PC1–PC6 + group.
- `results/tables/Table_P1_structure_summary.tsv` — PC variance explained, group η²,
  genome-wide pairwise F_ST.
- `results/figures/Fig_P1_structure.{pdf,png}` — **A** PC1×PC2 coloured by group;
  **B** VanRaden kinship heatmap ordered Gilo/Shum/wild. Panel letters bold,
  uppercase, 11 pt.

## Result (honest read)

**The organ grouping is a genuine genetic partition, so the contrast compares real
populations — but the structure is not clean, and the wild sample is a genuine
limitation.**

- **Gilo and Shum are genuinely differentiated.** Genome-wide F_ST(Gilo, Shum) =
  **0.173** — substantial lineage divergence, not a labelling artifact. Group label is
  the leading axis of variation: η²(group) on PC1 = **0.374**, on PC2 = **0.200**
  (PC1 20.8% of variance, PC2 12.1%). The kinship heatmap shows an elevated-kinship
  Gilo block and an elevated-kinship Shum block. So the F_ST/PBS contrast at GAME loci
  is a comparison between two real domesticated lineages.
- **The genome-wide baseline reframes the candidate-locus F_ST.** With a genome-wide
  Gilo–Shum F_ST of 0.173, the top GAME loci (SGT2 0.37, GAME4 0.36) are ≈ 2× the
  genome mean — elevated, but, as the SNP-count-matched null shows (README
  [18](18_matched_nulls.md)), within the sampling spread expected for a single locus.
  Both facts are honest and belong together: locus values are above the genome mean,
  yet not beyond the matched-null 95th percentile.
- **Wild anguivi does not form a clean outgroup and is closest to Shum.**
  F_ST(Shum, anguivi) = **0.071** < F_ST(Gilo, anguivi) = **0.129**, and the four wild
  accessions sit embedded near the Shum/centre of the PCA rather than as a separate
  cluster (η² on PC3, where wild would resolve, is only 0.06). The n = 4 wild sample is
  small and genetically nearer Shum, so the PBS polarisation (anguivi as the ancestral
  outgroup) should be read as approximate — the "which organ pulled away from wild"
  branch is asymmetric because Gilo is genome-wide further from the sampled wild than
  Shum is. This is consistent with the README 12 caveat that anguivi n = 4 makes the
  outgroup branch noisy.
- **Some within-group sub-structure exists.** A compact subset of Shum accessions
  resolves at the PC1 extreme (~+300), and 63% of PC1 variance is within-group, so the
  groups are not internally homogeneous. This does not create the between-group F_ST
  (which is genome-wide and lineage-level), but it means per-locus organ-contrast
  values carry within-group heterogeneity on top of the between-group signal.

## Implications for the organ contrast

1. Comparing Gilo vs Shum is comparing two real, genome-wide-differentiated lineages —
   the grouping is not a cryptic-structure artifact. ✔ (answers the reviewer)
2. The candidate-locus F_ST must be read against the genome-wide baseline of 0.173 and
   the matched null (README 18), not against zero — the manuscript already frames the
   result as descriptive organ *partition direction* (README 16), which is the
   defensible read.
3. The wild-sample limitation (n = 4, closest to Shum, not a clean outgroup) should be
   stated explicitly wherever PBS polarisation is interpreted.

## Caveats

- **n = 4 wild** is too small for a stable outgroup PCA position or a precise
  Gilo/Shum-to-wild F_ST; treat the wild-affinity direction as indicative, not exact.
- **Physical LD-thinning** (1 SNP / 10 kb) is a proxy for r²-based pruning; it removes
  local LD adequately for a structure PCA but is not a formal r² prune.
- **PCA axes are unrotated**; η² quantifies group alignment without asserting the PCs
  *are* the group axes.

## Tool versions (pinned)

bcftools 1.24 (htslib 1.24, `+prune`); Python 3.12.3; numpy 2.4.6; matplotlib 3.10.9.
