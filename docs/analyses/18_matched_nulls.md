# SNP-count-matched F_ST null + coding-burden null (complete)

**Status: complete (2026-09-21).** Two independent null models that replace weaker
nulls in the earlier analyses. Part 1 replaces the fixed 5 kb-window null of README
[12](12_organ_frequency_contrast.md) with a per-gene SNP-count-matched, LD-preserving
null. Part 2 tests whether the macrocarpon GAME4 coding-substitution burden of README
[13](13_threeway_convergence.md)/[14](14_lead_enzyme_ddg.md) exceeds a protein-length
expectation.

## Part 1 — SNP-count-matched empirical F_ST null

### Question
README 12 computed each gene's empirical p by comparing its **mean** per-SNP
F_ST(Gilo, Shum) to the distribution of mean F_ST across evenly-spaced 5 kb windows.
Those windows carry variable SNP counts, so the null's sampling variance is not
matched to a gene estimated over 45 SNPs (GAME18) versus 260 (SGT1). A reviewer can
argue the fixed-window null understates the tail. This part builds, for each gene, a
null whose sampling variance matches the gene's own SNP count and preserves local LD.

### Method
- Observed statistic: the gene-level **ratio-of-sums** F_ST(Gilo, Shum) (identical
  estimator to `scripts/40_organ_frequency_contrast.py`), over the gene's k passing
  SNPs (`MIN_CALLED = 0.5`).
- Background pool: 357 contiguous 60 kb windows spaced one per 3 Mb across chr1–chr12,
  **excluding any window overlapping a GAME locus** (294,576 passing SNPs). Contiguous
  windows retain local LD, unlike independent-SNP draws.
- Matched null: for a gene with k SNPs, draw 10,000 random **contiguous runs of k
  consecutive** background SNPs (each run stays inside one 60 kb window, so it carries
  a realistic local LD block), compute the same ratio-of-sums F_ST for each run.
- Empirical p = (#null ≥ observed + 1) / (10,001). Holm (confirmatory) and BH across
  the 11 loci. seed 20260921.

### Result
The matched null is **much wider** than the 5 kb-window-mean null (matched-null 95th
percentile ≈ 0.40 for every gene, versus the window-mean median of 0.078 in README
12), because a locus-sized ratio-of-sums F_ST estimated over tens-to-hundreds of
linked SNPs has large sampling variance. Against this properly-matched null:

| gene | n_snp | gene F_ST | null median | null 95th pct | emp p | BH |
|---|---|---|---|---|---|---|
| SGT2 | 67 | 0.373 | 0.119 | 0.403 | 0.078 | 0.354 |
| GAME4 | 117 | 0.359 | 0.121 | 0.401 | 0.085 | 0.354 |
| GAME1 | 52 | 0.330 | 0.118 | 0.401 | 0.105 | 0.354 |
| GAME2 | 53 | 0.277 | 0.117 | 0.401 | 0.143 | 0.354 |
| GAME11 | 56 | 0.263 | 0.118 | 0.403 | 0.161 | 0.354 |
| GAME17 | 100 | 0.221 | 0.119 | 0.400 | 0.206 | 0.378 |
| GAME6 | 94 | 0.137 | 0.121 | 0.404 | 0.441 | 0.664 |
| GAME7 | 135 | 0.126 | 0.121 | 0.399 | 0.483 | 0.664 |
| SGT3 | 144 | 0.106 | 0.125 | 0.400 | 0.557 | 0.681 |
| GAME18 | 45 | 0.009 | 0.119 | 0.401 | 0.898 | 0.988 |
| SGT1 | 260 | 0.000 | 0.123 | 0.401 | 1.000 | 1.000 |

**No locus clears the matched null even before correction** (lowest emp p = 0.078 at
SGT2; all BH ≥ 0.35). This *strengthens*, rather than contradicts, README 12's honest
read: the earlier "no locus survives correction" conclusion holds under the more
conservative matched null, and the per-gene F_ST *magnitudes* are within the
genome-wide expectation for a locus of that SNP count. The interpretable organ signal
is therefore the **bootstrap-robust organ-partition direction** quantified in README
[16](16_organ_contrast_bootstrap.md), not a per-gene sweep call — the manuscript must
not claim GAME loci are more differentiated between organs than random matched genomic
regions, because they are not.

## Part 2 — Coding-burden null

### Question
READMEs 13/14 report the macrocarpon-branch coding-substitution burden per GAME family
(GAME4 = 14, the highest). Longer proteins accumulate more substitutions by chance, so
is GAME4's burden simply a length effect, or is it concentrated beyond what length
predicts?

### Method
- Counts from `results/tables/Table_P1_lead_enzyme_variants.tsv`; per-family
  mutational opportunity = **ungapped aethiopicum protein length** read from
  `results/game_selection/_pathway/<FAM>/<FAM>.pep.aln.faa`.
- Null: distribute the observed total substitutions across families multinomially with
  P(family) proportional to protein length (100,000 sims, seed 20260921). Per-family
  P(count ≥ observed) from the simulation and, independently, from the closed-form
  Binomial(total, p_family) tail. Overall concentration: P(any family reaches GAME4's
  count) and a χ² goodness-of-fit against the length expectation.
- **GAME18 excluded** (no torvum outgroup → its macrocarpon branch is not
  polarisable; consistent with README 13/14). Polarised total = **37 substitutions
  across 9 families**.

### Result
- **GAME4 is significantly over-burdened for its length**: observed 14 vs 3.69
  expected; simulation P(≥14) = **1 × 10⁻⁵**, matching the closed-form binomial tail
  (1 × 10⁻⁵). No other family departs from its length expectation (all P ≥ 0.25;
  GAME1 6 vs 4.24, P = 0.25; the rest at or below expectation).
- **The overall burden is more concentrated than length predicts**: P(any family
  reaches 14) = **6.4 × 10⁻⁴**; χ² goodness-of-fit P = **3 × 10⁻⁵** (χ² = 39.66).
- This confirms README 13/14's "GAME4 again leads" as a genuine concentration of the
  independent macrocarpon route's coding change on the CYP88B1 P450, not an artifact of
  GAME4 being a long gene (it is in fact one of the shorter families at 482 aa).

## Reproduce
```bash
python scripts/53_organ_contrast_matched_nulls.py
```

## Outputs
- `results/tables/Table_P1_organ_contrast_matchednull.tsv` — per-gene matched-null
  F_ST, null median/95th pct, empirical p, Holm, BH.
- `results/tables/Table_P1_coding_burden_null.tsv` — per-family observed vs
  length-expected substitutions, simulation p, binomial p; overall
  max-concentration and χ² p in the header.
- `results/figures/Fig_P1_matched_nulls.{pdf,png}` — **A** observed gene F_ST vs
  matched-null 95th percentile; **B** observed vs length-expected macrocarpon burden.
  Panel letters bold, uppercase, 11 pt.

## Caveats
- **Part 1 makes the organ-partition read the headline, not per-gene significance.**
  This is an honest strengthening of the framing; do not present the matched null as a
  positive sweep detection — it is a negative control that the F_ST magnitudes are
  within genome-wide expectation.
- **LD in the background runs is local (≤ 60 kb window).** Very-long-range LD (whole
  chromosome-arm) is not captured; the null is matched on SNP count and local LD, which
  is the relevant scale for a gene-body locus.
- **Part 2 mutational opportunity is protein length**, not a codon-model expected
  number of nonsynonymous sites. A per-site dN/dS model (RELAX/BUSTED, README 10) is
  the codon-aware complement; the length null is the simple, assumption-light check
  that GAME4's burden is not a size artifact.
- **Part 2 counts macrocarpon coding substitutions only** — it says nothing about the
  coding-invariant focal aethiopicum domestication (README 14, part 1).

## Tool versions (pinned)
bcftools 1.24 (htslib 1.24); Python 3.12.3; numpy 2.4.6; scipy 1.17.1
(`false_discovery_control`, `binom`); matplotlib 3.10.9.
