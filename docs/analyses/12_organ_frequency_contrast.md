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
