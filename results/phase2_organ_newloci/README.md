# Phase 2 — organ-specific selection (Gilo-vs-Shum frequency contrast) at the new loci

**Question.** African eggplant (*S. aethiopicum*) was domesticated organ by organ from wild *S. anguivi* —
the **Gilo** group for its fruit, the **Shum** group for its leaves. If the SGA (GAME) pathway was retuned
organ-specifically, a pathway locus should carry Gilo-vs-Shum allele-frequency divergence **beyond** the
genome-wide background, and that divergence should load onto *different* genes in the two organ groups
(fruit-branch vs leaf-branch). Phase 1 answered this for the 11 curated GAME/SGT loci (README 12); Phase 2
extends the identical test to the **new** Phase-1 loci (GAME8, GAME12, GAME15, GAME9/ERF, GAME31, E8).
Run 2026-11-09. **This closes Gate 2.**

> **Label note.** "Gilo" and "Shum" here are the **resequencing-panel cultivar groups** (from the NCBI
> BioSample records of the Song 2019 panel), NOT the expression atlas. The atlas-plant label rule
> (PRJNA523664 → "atlas plant (cultivar group not recorded)") applies only to the expression data and does
> not rename these panel groups.

## Inputs / tool versions
- Panel VCF `results/cluster_pull/variants/reseq.snps.filtered.vcf.gz` (54 samples, 15.46M biallelic SNPs,
  mapped to Solaet3 v1.5 chr1–12; README 09). Gilo n=21, Shum n=29, anguivi n=4 (`config/reseq_sample_groups.tsv`).
- New-loci windows `results/source_data/GAME_newloci_P2.bed` — each gene body **±2 kb** (the 2-kb promoter is
  inside the upstream flank), Solaet3 v1.5 coordinates from `Saethiopicum_genes.gff3`. **Arrays as one unit**: GAME31's two aeth copies (01g001010, 01g001030) are **pooled** by shared gene name.
  GAME25 omitted (absent in the clade). E8 represented by its single E8-tagged aeth gene (09g023180,
  multi-tag) — flagged, since E8 has no clean ortholog (see E8 README).
- bcftools 1.x, Python 3.10 + numpy/scipy (miniconda `eggplant-phase1`).
- Scripts: `scripts/92_phase2_organ_contrast_newloci.py` (contrast), `scripts/93_phase2_organ_qc_newloci.py` (per-SNP QC).

## Method (identical to the GAME-loci analysis, README 12)
Per SNP: δ = |p_Gilo − p_Shum|; Hudson/Bhatia F_ST(Gilo,Shum) (ratio-of-sums per gene); PBS with anguivi as
the wild outgroup (PBS_Gilo, PBS_Shum = which organ branch pulled away from wild). Per-SNP call filter: ≥50 %
alleles called in both Gilo and Shum. **Per-SNP QC** (scripts/93, matching scripts/60): ExcHet < 1e-6 (collapsed
paralog), site DP outside [0.25×, 2×] median, MQ < 40, MQ0F > 0.10 → excluded. Per gene: ratio-of-sums gene
F_ST, PBS, count of SNPs above the pre-registered detection floor (δ ≥ 0.35 **and** F_ST ≥ 0.15). Inference:
each gene's ratio-of-sums F_ST vs a genome-wide background of evenly-spaced 5-kb windows (one per 1 Mb,
≥10 called SNPs) = **1,002 windows, median F_ST 0.117**; empirical p; **Holm** (confirmatory) + **BH** (FDR)
across the 6 loci.

## QC (scripts/93)
1,092 locus SNPs → **198 removed (18 %), 894 pass**. Removals are **almost all depth outliers** (DP), with
**only 1 ExcHet failure** (GAME31) — i.e. the new loci are **not paralog-collapse artefacts**, so the elevated
raw F_ST below is real divergence, not mis-mapping. Per-locus: `Table_P2_organ_qc_per_locus_newloci.tsv`.

## Result — NO locus survives correction (QC-filtered)
`Table_P2_organ_contrast_newloci.tsv` (per SNP: `organ_contrast_newloci_per_snp.tsv`):

| gene | class | nSNP | gene F_ST(Gilo,Shum) | max δ | nSNP≥floor | PBS_Gilo | PBS_Shum | emp p | Holm | BH |
|---|---|---|---|---|---|---|---|---|---|---|
| GAME8 | core | 118 | **0.267** | 0.550 | 10 | 0.141 | 0.169 | 0.168 | 1.00 | 0.305 |
| GAME12 | core | 94 | **0.261** | 0.599 | 19 | 0.067 | **0.236** | 0.171 | 1.00 | 0.305 |
| GAME15 | scaffold | 80 | 0.243 | 0.531 | 12 | 0.141 | 0.138 | 0.185 | 1.00 | 0.305 |
| GAME31 | detox | 417 | 0.228 | 0.610 | 77 | 0.089 | **0.170** | 0.203 | 1.00 | 0.305 |
| E8 | detox | 65 | 0.147 | 0.580 | 7 | 0.024 | 0.135 | 0.391 | 1.00 | 0.469 |
| GAME9_ERF | regulator | 120 | 0.021 | 0.237 | 0 | 0.015 | 0.006 | 0.859 | 1.00 | 0.859 |

- **No new locus is significant** after Holm or BH (min BH = 0.305). The organ-partitioned domestication
  signal does **not** concentrate at any single new pathway gene — the same modest/null picture the 11
  curated GAME loci gave (README 12/16).
- GAME8, GAME12, GAME15, GAME31 carry **raw F_ST elevated above background** (0.23–0.27 vs median 0.117) and
  dozens of floor-passing SNPs (GAME31 77, GAME12 19), but the empirical p (0.17–0.20) does not clear the
  genome-wide null — elevated, not exceptional.
- **PBS organ-branch read (descriptive):** GAME12 and GAME31 lean to the **Shum (leaf)** branch
  (PBS_Shum ≈ 2–4× PBS_Gilo); GAME8 and GAME15 are balanced across organs; GAME9/ERF is flat. Consistent with
  leaf-branch (Shum) involvement at the detox/upstream steps, but none significant.
- **GAME9/ERF** sits at background (F_ST 0.021, 0 floor SNPs) — no organ divergence, matching its null coding
  selection (the regulator is conserved on the domesticated branches).

## The pre-specified "with and without E8"
E8 has no clean ortholog, so it was pre-specified to enter the detox-class summary both ways. It does not
change the conclusion: **with E8**, the detox new-loci mean F_ST = (GAME31 0.228 + E8 0.147)/2 = 0.188;
**without E8**, 0.228. E8 is itself the weakest signal (F_ST 0.147, emp p 0.391, BH 0.469), so including it
only lowers the detox mean; the detox class is non-significant either way. E8's inclusion is cosmetic here —
reported for transparency, not because it alters any inference.

## Caveats
- **Candidate-locus, modest power.** 6 loci, Gilo n=21 / Shum n=29; the empirical p is against a genome-wide
  ratio-of-sums null. XP-CLR is deferred (no genetic map for this assembly), as in Phase 1.
- E8's window is a single multi-tag aeth gene (09g023180), a proxy for an unresolvable array locus — its F_ST
  is the least interpretable row.
- GAME31 pools two aeth array copies into one unit (locked decision); the per-copy windows are in the BED.

## Verdict for the paper
Extending the organ-contrast test to the six new Phase-1 loci adds **no significant organ-partitioned
divergence**: GAME8/GAME12/GAME15/GAME31 are elevated but non-exceptional, GAME9/ERF and E8 are flat/weak,
and nothing survives Holm/BH. The result reinforces Phase 1's conclusion — the SGA pathway shows a conserved
core and a modestly-churning periphery, but **no single new gene carries the organ-specific-domestication
signal**. The descriptive PBS lean of GAME12/GAME31 toward the Shum (leaf) branch is the one thread worth a
sentence, flagged as suggestive only.

## Reproduce
```
python scripts/93_phase2_organ_qc_newloci.py        # per-SNP QC -> organ_qc_fail_newloci.tsv
python scripts/92_phase2_organ_contrast_newloci.py  # contrast (reads the QC fail list) -> Table_P2_*
```
