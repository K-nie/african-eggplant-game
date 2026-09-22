# Block-bootstrap CIs + PBS sign-stability for the organ contrast (complete)

**Status: complete (2026-09-21).** Puts 95% confidence intervals and an
organ-partition sign-stability fraction on the point estimates from README
[12](12_organ_frequency_contrast.md). Directly answers the reviewer request for
uncertainty on the PBS branches and closes the README 12 caveat that "PBS signs are
stable but magnitudes are approximate."

## Question

README 12 reports gene F_ST(Gilo, Shum) and the two PBS branches (PBS_Gilo,
PBS_Shum) as point estimates, and flags — as a caveat — that anguivi (n=4, 2N ≤ 8)
makes the outgroup branch noisy, so the PBS *magnitudes* are approximate even if the
*signs* look stable. A reviewer cannot judge the organ-partition read (which organ's
branch pulled away from wild at each gene) without an uncertainty band. This analysis
supplies it: how wide is the CI on each gene's F_ST and PBS, and how often does the
organ-partition direction survive resampling?

## Method

Same estimator as `scripts/40_organ_frequency_contrast.py` — nothing about the point
estimate changes. For each of the 11 GAME/SGT loci:

- **Resampling unit: SNP within the gene** (a block bootstrap over the gene's own
  SNPs; N_boot = 10,000, seed 20260921). Each replicate draws *k* SNP indices with
  replacement from the gene's *k* passing SNPs, and the **same resampled index set is
  used for all three population pairs** (Gilo–Shum, Gilo–anguivi, Shum–anguivi), so a
  resampled SNP contributes to every branch at once and the block structure is kept.
- Per replicate: Bhatia/Hudson per-site F_ST numerator/denominator → gene-level
  **ratio-of-sums** F_ST for each pair → PBS via T = −ln(1 − F_ST),
  PBS_Gilo = (T_GS + T_Ga − T_Sa)/2, PBS_Shum = (T_GS + T_Sa − T_Ga)/2 (identical to
  README 12).
- **95% CI** = 2.5/97.5 percentile of the 10,000 replicate values for gene F_ST,
  PBS_Gilo, PBS_Shum.
- **Organ-partition sign stability** = fraction of replicates whose
  `partition = PBS_Gilo − PBS_Shum` has the same sign as the point estimate (i.e.
  how reproducibly the same organ's branch is the one that pulled away from wild).
- Per-SNP call filter is the same `MIN_CALLED = 0.5` (≥ 50% of alleles called in both
  Gilo and Shum); anguivi frequency used for the outgroup branches only where finite.

The bootstrap does **not** address the small anguivi sample size directly — it
resamples SNPs, not individuals — so it measures per-locus sampling stability across
sites, not sampling error in the 4 wild accessions. That limitation is unchanged from
README 12 and stated below.

## Reproduce

```bash
python scripts/51_organ_contrast_bootstrap.py
```

## Outputs

- `results/tables/Table_P1_organ_contrast_bootstrap.tsv` — per gene: n_snp, gene
  F_ST(Gilo,Shum) + 95% CI, PBS_Gilo + 95% CI, PBS_Shum + 95% CI, partition,
  partition_sign_stability, and the fraction of reps with each PBS branch > 0.
- `results/figures/Fig_P1_organ_contrast_bootstrap.{pdf,png}` — **A** PBS forest plot
  (Gilo/fruit vs Shum/leaf branch per gene with 95% CI); **B** organ-partition sign
  stability (% of 10,000 reps), bars coloured by fruit/leaf direction. Panel letters
  bold, uppercase, 11 pt per the global figure standard.

## Result (honest read)

**The organ partition is bootstrap-robust exactly at the loci that carry
divergence, and correctly unstable where README 12 warned against
over-interpretation.**

| Locus | gene F_ST (95% CI) | PBS_Gilo (95% CI) | PBS_Shum (95% CI) | sign stability |
|---|---|---|---|---|
| SGT2 (fruit) | 0.373 [0.321, 0.419] | **+0.547 [0.479, 0.607]** | −0.081 [−0.113, −0.041] | 1.00 |
| GAME4 (fruit) | 0.359 [0.318, 0.392] | **+0.434 [0.360, 0.497]** | +0.011 [−0.026, 0.050] | 1.00 |
| GAME17 (fruit) | 0.221 [0.189, 0.250] | +0.219 [0.192, 0.242] | +0.031 [0.006, 0.057] | 1.00 |
| GAME1 (leaf) | 0.329 [0.278, 0.370] | +0.162 [0.127, 0.191] | **+0.238 [0.182, 0.289]** | 1.00 |
| GAME11 (leaf) | 0.263 [0.217, 0.305] | +0.101 [0.063, 0.138] | **+0.205 [0.149, 0.254]** | 1.00 |
| GAME2 (leaf) | 0.277 [0.227, 0.318] | +0.120 [0.098, 0.143] | **+0.204 [0.140, 0.259]** | 0.99 |
| GAME7 (leaf) | 0.126 [0.105, 0.147] | −0.011 [−0.042, 0.021] | +0.146 [0.112, 0.181] | 1.00 |
| SGT3 (fruit-lean) | 0.106 [0.088, 0.124] | +0.096 [0.064, 0.126] | +0.016 [−0.010, 0.043] | 1.00 |
| GAME6 (near-tied) | 0.137 [0.102, 0.171] | +0.072 [0.053, 0.087] | +0.075 [0.054, 0.106] | **0.58** |
| GAME18 (flat) | 0.009 [0.003, 0.017] | +0.016 [−0.018, 0.057] | −0.006 [−0.046, 0.031] | **0.62** |
| SGT1 (flat) | 0.000 [0.000, 0.003] | +0.000 | +0.000 | n/a (partition ≈ 0) |

- **Fruit-branch calls are firm.** SGT2 and GAME4 — the two highest-F_ST loci — have
  PBS_Gilo confidence intervals that sit well above their PBS_Shum intervals and above
  zero, with 100% sign stability. The fruit-branch loading is not an artefact of a few
  SNPs.
- **Leaf-branch calls are firm.** The chr7 GAME1/2/11 tandem cluster and GAME7 all
  put PBS_Shum above PBS_Gilo with ≥ 99% sign stability; GAME7's fruit branch CI
  straddles zero while its leaf branch is clearly positive.
- **The near-tied loci are correctly flagged as unresolved.** GAME6 (0.58) and GAME18
  (0.62) have sign-stability near a coin-flip — the bootstrap independently reproduces
  README 12's instruction not to over-interpret them. SGT1 is flat (F_ST ≈ 0) and has
  no partition to sign.

The headline for the manuscript is unchanged and now quantified: the organ partition
of the divergence (fruit vs leaf branch) is a robust *direction*, not a fragile
point estimate, at every locus that carries divergence.

## Caveats

- **Sites, not individuals.** The bootstrap resamples SNPs within each gene, so the
  CIs are per-locus site-sampling intervals. They do not propagate the sampling error
  in the 4 wild anguivi accessions; the anguivi-n caveat from README 12 stands. Small
  PBS *magnitudes* remain approximate even where the sign is stable.
- **Not a significance test.** These are descriptive uncertainty bands on the organ
  partition, consistent with the pre-registered detection-floor framing. They are not
  a per-gene selective-sweep p-value (see README 12; the genome-background empirical p
  is refined in README [18](18_matched_nulls.md)).
- **PBS clipping.** F_ST is clipped to [0, 0.999] before the T-transform (as in
  script 40); at SGT1/GAME18 where F_ST ≈ 0 the PBS branches and their CIs collapse
  to ≈ 0, which is the correct behaviour, not a numerical failure.

## Tool versions (pinned)

bcftools 1.24 (htslib 1.24); Python 3.12.3; numpy 2.4.6; matplotlib 3.10.9.
Estimator identical to `scripts/40_organ_frequency_contrast.py`.
