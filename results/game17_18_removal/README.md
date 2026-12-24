# GAME17 and GAME18 removed from the pathway set; statistics recomputed (2026-12-22)

## What and why

`results/game17_18_orthology/` showed that none of the four genomes (*S. aethiopicum*, *S. anguivi*,
*S. macrocarpon*, *S. torvum*) has an ortholog of tomato GAME17 (Solyc07g043480) or GAME18 (Solyc07g043500). The loci
used under those names were best hits to paralogs. This analysis removes both from the pathway set and recomputes
every statistic that depends on the set.

Pathway set from now on: GAME1, GAME2, GAME4 (chr10), GAME6, GAME7, GAME11, SGT1, SGT2, SGT3 (nine loci).
GAME9 stays separate (`results/game9_locus/` was not rerun).

The manuscript text was not edited.

The complete old -> new record, one line per changed cell with its file path, is **`old_new_values.tsv`** (one line per changed cell; regenerate with `16_old_new.py`).
The key values are below.

## Results that changed direction or crossed P = 0.05

| result | old | new | file |
|---|---|---|---|
| organ-partition null, all units (full panel) | 2 of 8 units clean, P = 0.1291 | 2 of 6 clean, **P = 0.0327** | `results/tables/Table_P1_partition_null_summary.tsv` |
| organ-partition null, GAME units only (full panel) | 1 of 5 clean, P = 0.3050 | 1 of 3 clean, **P = 0.0462** | `results/tables/Table_P1_partition_null_by_class.tsv` (S17) |
| GAME6 subtree, *S. macrocarpon* ortholog (chr7) vs chr4 paralog | sub01 (chr4 paralog): RELAX p = 1.046e-05, K = 50; aBSREL *S. macrocarpon* p = 6.85e-07 | sub02 (chr7 ortholog): RELAX p = 0.8085, K = 0.817; aBSREL 0 of 5 branches; BUSTED p = 0.3579 | `results/game_selection/_pathway/subtree_selection_summary.tsv` (S7) |

- Both partition-null P values fall below 0.05. The fall comes from the smaller number of units: the observed clean
  units (SGT2 fruit, GAME7 leaf) are unchanged, and GAME17 and GAME18 were both "none".
  - The all-unit P is stable over Monte-Carlo seeds: 10 of 10 reruns of the null draws fall below 0.05
    (P 0.0257–0.0313; `partition_mc_sensitivity.tsv`).
  - The GAME-class P is not stable. It ranges from 0.0452 to 0.0551 over unit orders and seeds (median 0.0502; 7 of
    16 runs below 0.05). It rests on one clean unit (GAME7 leaf) among three.
- The GAME6 per-subtree signal (RELAX K at its upper bound, aBSREL hit on *S. macrocarpon*) belongs to the
  chromosome-4 paralog. On the true chromosome-7 ortholog none of the three tests detects selection. The per-family
  GAME6 test (S6) already used the chromosome-7 ortholog and is unchanged.
- On the 40-accession label-concordant panel neither partition P crosses 0.05: all units 0.3854 -> 0.2352, GAME units
  1.0000 -> 1.0000.
- No Holm or BH value crosses 0.05, and no baseline-standardized call (fruit / leaf / baseline-level) changes, in
  either panel.

## Organ-partition test: definitions and the six units

Script: `scripts/62_gene_level_partition_null.py` (40-accession panel: `scripts/s62_40acc.py`; GAME-class subset:
`scripts/73_recompute_by_class.py` logic, `scripts/game17_18_removal/06_partition_by_class.py`).

**Unit.** A unit is one gene window, the annotated gene body ±2 kb, as in `results/source_data/GAME_candidate_loci.bed`.
The four chromosome-7 cluster genes are not independent (GAME1, GAME2, GAME6 and GAME11 lie within 0.51 Mb), so
they form one unit: the union of their four windows, not the whole 0.51 Mb span. GAME7 (chromosome 7, 18.5 Mb from
the cluster) is its own unit. This gives six units: SGT2, the chr7 cluster (GAME1/2/6/11), GAME7, GAME4 (chr10),
SGT1 and SGT3. The GAME-class test uses the three GAME units only.

**SNPs and statistic.** These are the biallelic SNPs in the unit's window(s) of the 54-accession call set
(`reseq.snps.filtered.vcf.gz`).
- QC filters, identical to scripts/60: fail if ExcHet < 1e-6, DP < 273 or > 2,182, MQ < 40, or MQ0F > 0.10.
- Each SNP must also have at least 50% of alleles called in both Gilo and Shum.
- Per unit, the ratio-of-sums Hudson F<sub>ST</sub> is computed for Gilo–Shum, Gilo–anguivi and Shum–anguivi, with
  T = −ln(1 − F<sub>ST</sub>).
- PBS<sub>Gilo</sub> = (T<sub>GS</sub> + T<sub>Ga</sub> − T<sub>Sa</sub>)/2 and
  PBS<sub>Shum</sub> = (T<sub>GS</sub> + T<sub>Sa</sub> − T<sub>Ga</sub>)/2.
- *S. anguivi* (n = 4) is the wild outgroup.

**Clean.** A unit loads cleanly on one organ branch if that branch's PBS exceeds the 90th percentile of its
genome-wide baseline and the other branch's PBS is below its baseline median.
- Fruit = PBS<sub>Gilo</sub> > p90<sub>Gilo</sub> and PBS<sub>Shum</sub> < median<sub>Shum</sub>.
- Leaf = PBS<sub>Shum</sub> > p90<sub>Shum</sub> and PBS<sub>Gilo</sub> < median<sub>Gilo</sub>.
- Otherwise none.
- The baselines are the per-branch PBS distributions over the 1,002 genome-wide 5-kb background windows (one per Mb,
  ≥ 10 SNPs; scripts/56).

| threshold | full panel (50 accessions) | label-concordant panel (40 accessions) |
|---|---|---|
| p90 PBS<sub>Gilo</sub> / p90 PBS<sub>Shum</sub> | 0.4132 / 0.1558 | 0.4926 / 0.3350 |
| median PBS<sub>Gilo</sub> / median PBS<sub>Shum</sub> | 0.0454 / 0.0473 | 0.0792 / 0.1136 |

**Null.** 10,000 draws.
- Each draw replaces every unit with a background gene matched on QC-passed SNP count: one of the 20 nearest in
  count, chosen at random.
- Candidates come from a pool of 3,000 random protein-coding genes (body ±2 kb, ≥ 5 QC SNPs, none within ±100 kb of a
  pathway locus).
- The null statistic is the number of clean units per draw. Empirical P = (#draws ≥ observed + 1)/(10,001).
- Seed 20261103.

**The six units (QC-passed SNPs, PBS<sub>Gilo</sub>, PBS<sub>Shum</sub>, call).**
Sources: `results/tables/Table_P1_partition_null.tsv` and
`results/game_selection/label_sensitivity_40acc/Table_partition_null_40.tsv`.

| unit | class | SNPs | full: PBS<sub>Gilo</sub> | full: PBS<sub>Shum</sub> | full: call | 40 acc: PBS<sub>Gilo</sub> | 40 acc: PBS<sub>Shum</sub> | 40 acc: call |
|---|---|---|---|---|---|---|---|---|
| SGT2 | sterol GT | 53 | 0.5258 | −0.0723 | fruit | 0.6976 | 0.0204 | fruit |
| chr7 cluster (GAME1/2/6/11) | GAME | 213 | 0.1071 | 0.1796 | none | 0.0848 | 0.1791 | none |
| GAME7 | GAME | 90 | −0.0181 | 0.1743 | leaf | 0.0146 | 0.2654 | none |
| GAME4 (chr10) | GAME | 339 | 0.0539 | 0.0971 | none | 0.1415 | 0.2091 | none |
| SGT1 | sterol GT | 122 | 0.0007 | 0.0007 | none | 0.0069 | 0.0069 | none |
| SGT3 | sterol GT | 118 | 0.1016 | 0.0086 | none | 0.1784 | 0.1383 | none |

- **Chr7 cluster:** PBS<sub>Shum</sub> is above p90 on the full panel (0.1796 > 0.1558), but PBS<sub>Gilo</sub> is not
  below the median (0.1071 > 0.0454), so the unit is not clean.
- **GAME7:** leaf on the full panel, but not on the 40-accession panel (PBS<sub>Shum</sub> 0.2654 < p90 0.3350).
- **Clean units:**
  - Full panel: 2 of 6 (SGT2, GAME7), P = 0.0327. GAME class: 1 of 3 (GAME7), P = 0.0462.
  - 40 accessions: 1 of 6 (SGT2), P = 0.2352. GAME class: 0 of 3, P = 1.0000.

## Key values, old -> new

**Population contrast (full 50-accession panel, 9 loci).** Uncorrected per-locus values (F<sub>ST</sub>, PBS,
background empirical p, calls) are unchanged. Corrections change because m = 11 -> 9.

| locus | Holm p (background) | BH p (background) | matched-null p | Holm (matched) | BH (matched) |
|---|---|---|---|---|---|
| SGT2 | 0.9103 -> 0.7448 | 0.3553 -> 0.3634 | 0.0857 -> 0.0787 | 0.9426 -> 0.7082 | 0.3350 -> 0.3354 |
| GAME1 | 1.0000 -> 0.9013 | 0.3553 -> 0.3634 | 0.1113 -> 0.1153 | 1.0000 -> 0.9223 | 0.3350 -> 0.3354 |
| GAME11 | 1.0000 | 0.3553 -> 0.3634 | 0.1523 -> 0.1481 | 1.0000 | 0.3350 -> 0.3354 |
| GAME2 | 1.0000 | 0.3553 -> 0.3634 | 0.1513 -> 0.1491 | 1.0000 | 0.3350 -> 0.3354 |
| GAME6 | 1.0000 | 0.5730 -> 0.5358 | 0.3409 -> 0.3338 | 1.0000 | 0.6179 -> 0.5672 |
| GAME7 | 1.0000 | 0.5730 -> 0.5358 | 0.4063 -> 0.4144 | 1.0000 | 0.6179 -> 0.5672 |
| GAME4 | 1.0000 | 0.5730 -> 0.5358 | 0.4494 -> 0.4412 | 1.0000 | 0.6179 -> 0.5672 |
| SGT3 | 1.0000 | 0.6471 -> 0.5956 | 0.5623 -> 0.5503 | 1.0000 | 0.6873 -> 0.6191 |
| SGT1 | 1.0000 | 0.9472 | 0.9401 | 1.0000 | 0.9401 |

GAME17 (background p 0.1486, matched p 0.1358) and GAME18 (0.9063, 0.8895) rows removed.

| statistic | old | new |
|---|---|---|
| partition null, all units: n units / null mean / P | 8 / 0.639 / 0.1291 | 6 / 0.306 / 0.0327 |
| partition null, GAME units: n units / null mean / P | 5 / 0.346 / 0.3050 | 3 / 0.046 / 0.0462 |
| partition null background pool (genes / clean fraction) | 2,833 / 0.0950 | 2,847 / 0.0917 |
| 40-acc partition null, all units: n / P | 8 / 0.3854 | 6 / 0.2352 |
| 40-acc partition null, GAME units: n / P | 5 / 1.0000 | 3 / 1.0000 |
| SnpEff enrichment, pooled: QC SNPs / high-δ SNPs / Fisher OR / p | 1,013 / 118 / 0.689 / 0.9126 | 935 / 102 / 0.978 / 0.6158 |
| QC per locus: total locus SNPs / passing | 1,397 / 1,013 | 1,252 / 935 |
| minimum significant F<sub>ST</sub>, Holm and BH (p threshold) | 0.491–0.511 (p ≤ 0.0045) | 0.486–0.510 (p ≤ 0.0055) |
| minimum significant F<sub>ST</sub>, uncorrected | 0.396–0.403 | 0.396–0.407 |

**Codon tests (no HyPhy rerun for the existing families).**

| statistic | old | new |
|---|---|---|
| per-family RELAX q (BH), all families | 1 | 0.9385–1 (GAME7 1) |
| per-family BUSTED q (BH), all families | 0.5000 | 0.5000 |
| GAME-only BUSTED: HMP / Stouffer Z / p | 0.3503 / 0.725 / 0.2342 (7 families) | 0.3336 / 0.783 / 0.2167 (6) |
| GAME-only RELAX: HMP / Stouffer Z / p | 0.5111 / −3.835 / 0.9999 (7) | 0.4726 / −2.201 / 0.9861 (6) |
| sterol GT BUSTED / RELAX | 0.4678 / 0.3306 (HMP) | unchanged |
| all families BUSTED: HMP / Z / p | 0.3788 / 0.675 / 0.2498 (10) | 0.3689 / 0.712 / 0.2384 (9) |
| all families RELAX: HMP / Z / p | 0.4392 / −3.069 / 0.9989 (10) | 0.4134 / −1.651 / 0.9506 (9) |
| GAME7_sub01 BUSTED p | 0.1020 (4-taxon alignment with the *S. torvum* paralog) | 0.2970 (3-taxon run; RELAX p 1, K 1, aBSREL 0 of 3 unchanged) |
| GAME18 family / GAME18_sub01 | RELAX 1, BUSTED 0.5000 / RELAX 0.9959, BUSTED 0.5000 | removed |

The old class-combined values are those of S16 (doc 41). `results/tables/Table_P1_selection_by_class.tsv` was older
than doc 41 before this change (for example sterol BUSTED HMP 0.4915), so its own old values are not the ones the paper cites.

**Table 6 (`Table_P1_convergence`).** The GAME18 row (*S. aethiopicum* 0, *S. macrocarpon* 5) was removed. The
*S. macrocarpon*-branch total is 36 GAME + 4 sterol GT = 40 -> 31 + 4 = 35. The *S. aethiopicum* total is 1.
`results/table6_branch_subs/Table_branch_substitutions.tsv` was rerun without GAME18. Every other row reproduces byte
for byte.

**Inventory.**
- GAME17 and GAME18 now have 0 copies in all four species, with the nearest homolog named in Table 3
  (`Table3_GAME_inventory.tsv` / `.xlsx`), `Fig11_game_copynumber.csv` and `Table_PG1_pathway_ortholog_map.tsv`.
- The tomato IDs are corrected to Solyc07g043480 (GAME17) and Solyc07g043500 (GAME18), replacing
  Solyc07g043450/Solyc07g043480 and Solyc02g065670.
- The former loci (8 loci, two per species) are in **`results/tables/Table_P1_mislabeled_best_hits.tsv`** (new S28).

## Supplemental datasets changed

| S | change |
|---|---|
| S3 | GAME18 row removed |
| S5 | 78 GAME17/GAME18 per-SNP rows removed (body = regenerated `organ_contrast_per_snp.tsv`, checked) |
| S6 | GAME18 removed; BH q over nine families; header updated |
| S7 | GAME18_sub01 removed; GAME7_sub01 all from the 3-taxon run; GAME6_sub02_chr7ortholog added; GAME6_sub01 labelled as the *S. macrocarpon* chr4 paralog |
| S9 | 18 GAME17/GAME18 rows removed |
| S10 | 3 GAME18 rows removed |
| S16 | rebuilt (GAME-only 6 families, all_9) |
| S17 | rebuilt (3 GAME units) |
| S18 | 8 GAME18 rows removed |
| S19 | 1 GAME18 row removed |
| S20 | 2 rows removed |
| S21 | 5 rows removed (locus coordinates) |
| S11, S12, S22 | header note only; their GAME17/GAME18 rows are the record of the anchoring mismatch and are kept |
| S28 | new: mislabeled best hits |

S1, S2, S4, S8, S13–S15 and S23–S27 are unchanged.

Main-text tables also changed:
- Table 3 (inventory)
- Table 4 (`Table5_GAME_tree_congruence`, GAME18 row removed)
- Table 5 (`Table_P1_organ_contrast`)
- Table 6
- Table 7 (`Table_P1_lead_enzyme_variants`, 3 GAME18 rows removed)

## Figures

All rebuilt with their own scripts through `scripts/g3_figures.py` into `figures_G3/`: Arial, 600 dpi LZW TIFF + PDF,
lowercase panel letters only. The manifest is updated.

- **Figure 1** (`fig1`): GAME17 and GAME18 removed from panels a–d and their highlighted blocks from panel e.
  - They are not shown under tomato partner names. The GAME17 locus has no 1:1 tomato partner (it is a tandem
    out-paralog at the Solyc04g008310 locus).
  - The GAME18 locus's partner is unresolved: the tree joins it to Solyc02g065670 at 8.4/68, and synteny pairs it
    with Solyc05g055343.
  - Panels a–c are now wider (the labels right of chr12 are gone), so the figure is taller: 4200 × 5296 px.
- **Figure 4** (`fig4`): panel a with the nine genes.
- **Figure 8** (`fig7`):
  - GAME18 removed from panels a and b.
  - GAME6 subtrees labelled "GAME6 mac chr4-paralog" and "GAME6 (chr7)".
  - The off-scale callout is anchored to the panel top and has a white backing.
  - Panel c is unchanged (GAME1/11/2/6 fit).
- **Figure 9** (`fig8`): nine loci.
  - Panel c label placement gained a fallback grid. With nine columns the fixed offsets put the SGT2 label on data
    points and the script stopped. The same clearance rules apply.
- **Supplemental Figure S11** (`figS11`, PBS background): rebuilt as well, because it plots every locus.
- **New supplemental figure**: `figures_G3/FigS14_GAME17_18_gene_tree.{tif,pdf}` (Supplemental Figure S13).
  - The GAME17/GAME18 gene tree (IQ-TREE round 2 of `results/game17_18_orthology/1c_tree`), drawn with ggtree.
  - 183 × 247 mm, 600 dpi, Arial, no panel letter (single panel).

Toolchain as the committed figures: matplotlib 3.4.3 (env `eggplant-phase1`) for Figures 4, 8, S11; matplotlib 3.10.9
(miniconda base, which has adjustText) for Figure 9; R + RIdeogram and jcvi for Figure 1.

## Commands (from `analysis/`)

```bash
S=scripts/game17_18_removal; PY=python
# locus set: results/source_data/GAME_candidate_loci.bed edited to 9 loci; scripts/60 DP thresholds frozen;
# scripts/62 + s62 unit lists without GAME17/GAME18 (edits in git diff)
bash $S/01_game6_chr7_subtree.sh                 # new GAME6 subtree, HyPhy 2.5.101
bash $S/02_population_chain.sh                   # 60 40 51 53 56 62, then s40 s56 s53 s62 (seeds unchanged)
python3 $S/03_codon_combine.py                   # per-family BH q, class-combined HMP/Stouffer, subtree table
python3 $S/04_compare_retained.py                # reproduction check of the 9 retained loci vs cb3a0c0
python3 $S/05_drop_game18_tables.py              # Table 6 + S. macrocarpon substitutions
$PY scripts/table6_branch_substitutions.py       # GAME18 removed from FAMS
$PY $S/06_partition_by_class.py                  # GAME-class partition null, full + 40 acc (--reproduce: old inputs)
$PY $S/07_partition_mc_sensitivity.py            # Monte-Carlo sensitivity of the partition P values
python3 $S/08_snpeff_subset.py && $PY scripts/63_snpeff_enrichment.py
python3 $S/09_inventory.py                       # inventory tables + Table_P1_mislabeled_best_hits.tsv
$PY scripts/power_fst_mde.py                     # minimum detectable F_ST (self-check vs the 9-locus matched null)
$PY scripts/g3_figures.py fig1 fig4 fig7 figS11 && python scripts/g3_figures.py fig8
bash $S/10_figS_gene_tree.sh                     # new supplemental figure
python3 $S/11_supp_tables.py; python3 $S/12_main_tables.py; python $S/13_xlsx.py
python3 $S/14_label_sensitivity_9loci.py; python3 $S/15_figure_manifest.py; python3 $S/17_enzyme_class.py
python3 $S/16_old_new.py                         # old_new_values.tsv
```

HyPhy for GAME6_sub02_chr7ortholog: `busted --srv Yes --starting-points 10 --seed {11,23,37,49,101}` with the highest
alternative log-likelihood kept (seed 101, alt LnL −2348.163, p = 0.3579; the five runs gave 0.358–0.366); `relax
--test Test` (test = *S. aethiopicum* + *S. macrocarpon*); `absrel` defaults; all with `ENV=TOLERATE_NUMERICAL_ERRORS=1`.
- Tips: Solaet3_07g025820, Solang8_07g023940, Solmac3_07g016120, Soltor1_07g014630, subset from the family alignment
  `results/game_selection/GAME6/GAME6.pep.aln.faa`.
- Codon alignment by pal2nal.
- Tree: the family gene tree `GAME6.ingroup.nwk` pruned to the four tips with `ape::drop.tip`. Its unrooted topology
  equals the species tree.

## Software

Python 3.10.20 (env `eggplant-phase1`; numpy 1.26.4, scipy 1.15.2, matplotlib 3.4.3); bcftools 1.24; HyPhy 2.5.101;
pal2nal 14.1; Python 3.12.3 (miniconda base; matplotlib 3.10.9, adjustText 1.4.0, Pillow 12.2.0, openpyxl 3.1.5);
R 4.4.2 + RIdeogram 0.2.2 (Figure 1); jcvi 1.2.7; R 4.5.3 + ggtree 4.0.5, ape 5.8.1 (env `asrfig_r45_ggtree405`).

## Decisions and caveats

1. **QC depth thresholds frozen.** scripts/60 sets the DP window from the median depth of the locus SNPs. Re-deriving
   it from nine loci (median 1,039 -> DP 259.75–2,078) would flip 31 SNPs at retained loci. The window is frozen at
   the 11-locus values (median 1,091 -> 272.75–2,182), which also match the fixed thresholds of scripts/62. The SNP set
   at the nine loci is therefore unchanged (verified: per-SNP table = old minus GAME17/GAME18 rows, 935 SNPs).
2. **Reproduction check** (`retained_locus_check.tsv`, `04_compare_retained.py`).
   - Every locus-intrinsic value at the nine retained loci equals the committed value: n SNP, F<sub>ST</sub>,
     PBS, background p, percentiles, calls, QC counts, partition-unit PBS.
   - Two kinds of value move for a Monte-Carlo reason only:
     - The bootstrap CIs (scripts/51) and matched-null p (scripts/53) draw from one random stream that runs through
       the loci in BED order. Removing GAME17 (second in the BED) shifts the stream for every later locus; SGT1,
       first in the BED, is unchanged.
     - Largest shifts: matched-null p SGT2 0.0857 -> 0.0787; bootstrap CI ends ≤ 0.0015.
   - The same holds on the 40-accession panel (`label_sensitivity_11_vs_9.tsv`: only matched-null p change).
3. **Partition-null background.** Genes within ±100 kb of a pathway locus are excluded from the background pool.
   With GAME17 and GAME18 gone, genes near them may enter the pool (pool 2,833 -> 2,847 usable genes).
4. **GAME-class partition null.** scripts/73 iterates a Python set of unit names, so its draw order, and the P value,
   depended on the string-hash seed. The committed 0.3050 is one such draw: the old inputs give 0.3014–0.3198 over
   12 hash seeds (`06_partition_by_class.py --reproduce`). The new run passes the units as a sorted list.
5. **SnpEff.** The custom Solaet3 SnpEff 4.3t database and the annotated VCF of the original run no longer exist.
   SnpEff annotates each SNP independently of the locus set, so the 9-locus SnpEff tables are the committed tables
   minus the GAME17/GAME18 rows. This is valid only because the per-SNP set is unchanged, which `08_snpeff_subset.py`
   asserts.
6. **Coding-burden null not updated.** scripts/53 rewrote `Table_P1_coding_burden_null.tsv` as a side effect with
   different numbers (GAME7 5 -> 4 substitutions, total 40 -> 36). This comes from the earlier GAME7 correction
   (commit 512b635 updated the variants table but not this table), not from this removal. The committed table was
   restored. The gitignored 40-accession copy (`Table_coding_burden_null_40.tsv`) has no backup and stays
   regenerated. **Resolved 2026-12-23: regenerated with GAME7 = 4 and without GAME18** (see the 2026-12-23 section).
7. **GAME7_sub01 = 0.2970** is the single run of the corrected 3-taxon design (`_pathway/GAME7_rerun_tomato3taxon`).
   The per-family S6 value for the same alignment is 0.3009 (multi-start).
8. **Supermatrix fits.**
   - The GAME-only BUSTED, RELAX and per-branch dN/dS fits were rerun without GAME18 on 2026-12-23 (see that
     section).
   - The all-family pathway supermatrix (`_pathway/pathway.*`, 10 families, pre-GAME7-correction) still includes
     GAME18 and was not rerun.
   - Figure 8c uses the GAME1/11/2/6 matched fit and is not affected.
9. **Left unchanged (outside the pathway set or not requested):**
   - `results/game9_locus/` (12-locus GAME9 run)
   - `results/phase1b_pangenome/copynumber_matrix.tsv` (GAME17/18 already reliable = no)
   - `Table_P1_promoter_motifs.tsv`: the promoter scan is not in the paper. It is not rerun and is kept out of the
     supplemental set and the deposit (2026-12-23).
   - `Table_P1up_aeth_fixed_segregating_all17.tsv` (17-gene set)
   - The older packages `docs/manuscript/upload_v2/` and `manuscript_pass_tables/`
   - The manuscript `.md` / `.docx`.
10. **Stale sources refreshed.** `results/supplementary/paper1/SupplementaryData_P1S6/P1S7` and
    `results/source_data/Fig10_selection_summary.csv` predated doc 41. They now equal the current S6/S7 bodies and
    the scripts/26 output.
11. **Problems found and not fixed (pre-existing):**
    - Fixed 2026-12-23: Figure 1c drew the *S. macrocarpon* chromosome-4 GAME6 paralog (Solmac3_04g017210) as an extra
      GAME6 copy, and Figure 1d the *S. torvum* chr10 gene (Soltor1_10g021360) as an extra GAME2 copy. Figure 4a counted
      GAME6 *S. macrocarpon* = 2 and GAME2 *S. torvum* = 2.
    - Figure 9b: the GAME2 label is partly under the GAME1 marker.
    - Supplemental Figure S11a: the legend overlaps the p90 label.
    - Table 6 columns relax_k and busted_q are older than S6 (e.g. GAME4 2.820 / 0.1248).
    - The committed Figure 4 TIFF was older than its script.

## 2026-12-23: follow-up decisions

1. **Extra copies.** Audited by the three GAME17/GAME18 tests (`results/pathway_ortholog_audit/README.md`).
   - Solmac3_04g017210 is a GAME6-lineage paralog fragment, not at the syntenic position.
   - Soltor1_10g021360 is a non-syntenic GAME2-lineage gene. The tree reads it as an *S. torvum*-specific duplicate
     of the syntenic copy, but with weak support (49.3/88).
   - Neither is an extra copy of the pathway ortholog. Copy numbers: GAME6 *S. macrocarpon* 2 -> 1, GAME2
     *S. torvum* 2 -> 1 (Table 3 tsv/xlsx, `Fig11_game_copynumber.csv`, Figure 4a).
   - Pathway ortholog map: *S. torvum* GAME2 Soltor1_10g021360 -> Soltor1_07g014590.
   - Removed from the locus table (Figure 1, Table S21): the two copies and *S. torvum* Soltor1_07g022970 (drawn as GAME7;
     fails all three tests).
   - Figures 1 and 4 redrawn (scripts 09 and 22 in this folder).
2. **Coding-burden null** (`Table_P1_coding_burden_null.tsv`) regenerated by scripts/53 with GAME7 = 4 (GAME18 is
   not in the burden families). The matched-null table it also rewrites is byte-identical.

   | family | obs | exp old -> new | P old -> new |
   |---|---|---|---|
   | GAME7 | 5 -> 4 | 3.97 -> 3.86 | 0.366 -> 0.548 |
   | GAME4 | 14 | 3.69 -> 3.59 | 1e-05 -> < 1e-05 |
   | total | 37 -> 36 | | max-concentration P 0.00064 -> 0.00054; chi-square P 0.00003 -> 0.00001 |

   The burden counts come from Table 7 (`Table_P1_lead_enzyme_variants`), which lists 14 GAME4 sites; Table 6 gives
   GAME4 = 13 on the chr10 ortholog. That mismatch predates this change and was not resolved.

   The rate-aware null (`Table_P1_coding_burden_rate_null.tsv`, Supplemental Figure S7) still uses GAME7 = 5 and a
   total of 37. Its script (scripts/54) rebuilds counts from the per-family alignments, whose GAME7 outgroup is the
   *S. torvum* paralog, so correcting it needs a GAME7 outgroup decision. **Not regenerated; open.**
3. **GAME-only supermatrix fits without GAME18.** HyPhy 2.5.101, the original settings: RELAX `--test Test`;
   BUSTED `--srv Yes`, single run plus 5 multi-starts; FitMG94 `--type local --lrt Yes --frequencies CF3x4`.
   - Matrices: `supermatrix/`, 2,918 codons; without GAME4 2,436.
   - Summary: `supermatrix/supermatrix_old_new.tsv`.
   - The committed RELAX/BUSTED values were fitted on the matrix before the GAME7 correction with an older HyPhy, so
     a control with GAME18 on the corrected matrix under 2.5.101 is given as well.

   | fit | old (committed) | control: with GAME18, 2.5.101 | new: without GAME18 |
   |---|---|---|---|
   | RELAX p / K | 0.8252 / 1.040 | 0.1577 / 0.713 | 0.6034 / 0.682 |
   | RELAX MG94 dN/dS test / reference | 0.521 / 0.316 | 0.673 / 0.338 | 0.816 / 0.346 |
   | BUSTED p | 0.5000 | 0.1489 (best of 5: 0.1142) | 0.0968 (best of 5: 0.0966) |
   | per-branch ω, *S. macrocarpon* (95% CI) | 0.516 (0.347–0.718) | 0.516 | 0.602 (0.401–0.842) |
   | per-branch ω, Node1 | 0.585 (0.416–0.783) | 0.585 | 0.693 (0.489–0.933) |
   | per-branch ω, *S. torvum* | 0.296 (0.244–0.355) | 0.296 | 0.295 (0.243–0.354) |
   | per-branch ω, *S. macrocarpon*, without GAME4 | 0.389 (0.248–0.564) | | 0.453 (0.286–0.665) |
   | per-branch ω, Node1, without GAME4 | 0.461 (0.312–0.642) | | 0.544 (0.364–0.767) |

   - No test crosses 0.05.
   - RELAX K moves from 1.04 to 0.68, from above 1 to below 1, but the test is not significant in either fit.
   - The *S. aethiopicum* and *S. anguivi* per-branch ω are not estimable (≈ 0 substitutions), as before.
   - The new JSONs replace those in `results/game_selection/_pathway_GAMEonly/` (the old ones are kept there as
     `*.withGAME18.*` and in `inputs_before/_pathway_GAMEonly/`).
   - `Fig10_selection_summary.csv` (Figure 8 source data) is regenerated: macrocarpon_GAMEonly 0.5158 -> 0.6018,
     macrocarpon_noGAME4 0.3890 -> 0.4527. The Figure 8 panels are unchanged.
4. **Promoter-motif table** kept out of the supplemental set (it was never an S dataset) and removed from the deposit
   tree `deposit_G3/github/african-eggplant-game/results/tables/` (noted in `deposit_G3/DEPOSIT_NOTES.md`).
   - It is still in Release 2.0.0 and in the dev repository. At the next release, remove it from the clone with
     `git rm`.
   - `scripts/79_promoter_scan.py` remains in the deposit.
5. **Ortholog audit of all kept loci and GAME9:** `results/pathway_ortholog_audit/`.
6. **The GAME17/GAME18 gene tree is Supplemental Figure S13** (`figures_G3/FigS14_GAME17_18_gene_tree.{tif,pdf}`).
   No other figure renumbered.
7. **Partition-test definitions and the six units:** see the section above.

## 2026-12-23: final decisions and export

1. **Tomato GAME7 = Solyc07g062520** (100% to NP_001352907.1). Replaced Solyc07g062510 in Table 3, the ortholog map and
   the Table 6 outgroup (`scripts/table6_branch_substitutions.py`). The GAME7 changes:
   - Table 6: columns 512 -> 518; *S. macrocarpon* branch 2 -> 2 (66 K>R, 136 A>E -> 69 S>Y, 136 A>E); third-state
     sites 6 -> 2.
   - The coding-burden tables and PLOS Fig S7 were regenerated (`scripts/54`, `scripts/53`). GAME4 is now 11 of 27
     (was 14 of 37). Rate null M3 P = 0.0492 -> 0.0602.
2. **GAME2 with the syntenic *S. torvum* copy Soltor1_07g014590:** `results/game2_torvum_chr7/README.md` (alignment
   502 codons, *S. torvum* 200; 6 of 14 informative columns lose their outgroup state; no test changes significance).
   Table 6 GAME2: 502 -> 200 scored columns, *S. macrocarpon* branch 4 -> 3. Figure 8 rebuilt.
3. **GAME4 *S. macrocarpon* = 11 under the stated rule in every table** (`scripts/game17_18_removal/27_stated_rule_tables.py`).
   The old values and the rules that produced them are in `results/final_values_2026-12/README.md`.
4. **Non-ortholog scan** (`scripts/game17_18_removal/30_nonortholog_scan.py` -> `nonortholog_scan.tsv`): no analysis
   input uses Solmac3_04g017210, Soltor1_10g021360, Soltor1_07g022970 or a chr8 GAME4 copy, except the analyses meant
   to (paralog comparisons, the chr8 gene-order and expression panels, S35, and the retired copies kept in backups).
   0 hits with status USED.
5. **Final export:** `results/final_values_2026-12/` (final_values.tsv, Tables S1–S35 as CSV, partition test, Methods
   paragraph). Scripts `31_supplementary_csv.py` and `32_final_values.py`. Supplemental Figure S10 (`scripts/46`, `47`) and Supplemental Figure S12
   (`scripts/55`) were rebuilt into `figures_G3/`. Supplemental Figure S13 was resized to 7.0 × 9.0 in.

## 2026-12-23 (second round): four supplemental figures, Figure 8 and Supplemental Figure S11, supplemental CSVs

All built from the outputs at commit e75655b with the same tools as before. Every output is TIFF (600 dpi, LZW, RGB,
Arial) plus PDF in `figures_G3/`, no larger than 7.0 × 9.0 in. Panels carry lowercase letters only, with no
in-plot titles, sentences or arrows.

| figure | file | built by | content |
|---|---|---|---|
| Supplemental Figure S1 | `FigS1_gene_trees` (7.00 × 9.00 in) | `scripts/figS1_gene_trees.R` (ggtree 3.14.0, treeio 1.35.0, patchwork 1.3.2, R 4.4.2; TIFF via ragg, PDF via the Quartz device) | panels a–i = GAME1, GAME2, GAME4, GAME6, GAME7, GAME11, SGT1, SGT2, SGT3 |
| Supplemental Figure S3 | `FigS3_PBS_bootstrap` (6.57 × 3.75 in) | `scripts/51_organ_contrast_bootstrap.py` `make_figure()`, plotted from `Table_P1_organ_contrast_bootstrap.tsv` (`g3_figures.py figS3`) | nine loci |
| Supplemental Figure S5 | `FigS5_matched_null` (3.85 × 3.71 in) | `scripts/53_organ_contrast_matched_nulls.py` `make_figure()`, plotted from `Table_P1_organ_contrast_matchednull.tsv` (`g3_figures.py figS5`) | nine loci, empirical P beside each locus |
| Supplemental Figure S8 | `FigS8_copy_number` (3.42 × 4.26 in) | `scripts/27_game_copynumber_figure.py`, now reading `results/tables/Table3_GAME_inventory.tsv` (`g3_figures.py figS8`) | nine genes, GAME2 and GAME6 at 1 in every genome |

S3 and S5 are plotted from the saved tables. The bootstrap and the matched null were not rerun.

**Supplemental Figure S1 inputs:**
- Each family tree is the IQ-TREE tree in `results/cluster_pull/game/family/<gene>/iqtree/<gene>.treefile`, rooted on
  the tomato reference.
- Tips are coloured by species, and the tomato tip is labelled with its ITAG4.0 gene. The GAME7 reference is 100%
  identical to Solyc07g062520 over its 519 residues.
- Internal nodes with UFBoot ≥ 80 carry graded points (80–95, ≥ 95).
- The *S. aethiopicum* + *S. anguivi* SGT1 expansion clade is shaded, as before.
- Panel c is the full OG0000319 tree with tomato and potato GAME4 (`results/game4_identity/og0000319.treefile`, 17
  tips, UFBoot only), drawn unrooted as in the earlier Supplemental Figure S1.
- Tip counts: GAME1 5, GAME2 6, GAME4 17, GAME6 6, GAME7 4, GAME11 5, SGT1 13, SGT2 5, SGT3 5.

**Caveat (Supplemental Figure S1).** The GAME2 and GAME6 family trees are the trees that were inferred. They still contain the two
non-syntenic genes that Supplemental Figure S8 no longer counts:
- *S. torvum* Soltor1_10g021360 in GAME2 (panel b);
- the *S. macrocarpon* chr4 paralog fragment Solmac3_04g017210 in GAME6 (panel d).

Both are labelled by gene ID. Removing them would need a refit of those two trees.

**Figure 8** (`scripts/26_game_selection_figure.py`):
- The two arrow call-outs are removed: GAME4 BUSTED in panel a, and the GAME6 *S. macrocarpon* chr4-paralog RELAX
  point in panel b.
- The "not estimable" note in panel c is removed.
- The p = 0.05 lines, the ω = 1 line and the axis labels are kept.
- The off-scale GAME6 paralog point is a plain right-pointing triangle at the x-axis edge (unclipped).

**Supplemental Figure S11** (`scripts/g3_figures.py build_figS11`): the panel a legend moved above the plot area in one row. It no
longer covers "p90" or any locus label.

**Supplemental CSVs.** `results/final_values_2026-12/supplementary_tables/` (not distributed) now holds the 35 delivered supplemental CSVs
(`supplemental_tables/` in this repository). The earlier
`Table_S*.csv` set and `CHANGES.tsv` are in git history (commit e75655b). Before the swap, the data rows of the two sets
were compared after parsing:
- 31 of 35 tables have identical data rows. S8 has no data rows in either set.
- S11, S12 and S22 differ only by the rows you changed:
  - GAME17 and GAME18 are removed from all three;
  - in S11, the GAME2 and GAME6 `members_a_ang_m_t` go from 1/1/1/2 and 1/1/2/1 to 1/1/1/1, and their verdict text is
    updated.
  - These match `Table3_GAME_inventory.tsv` and the ortholog audit. The earlier export was stale here, because
    `scripts/game17_18_removal/31_supplementary_csv.py` copies source tables that still carry those rows.
- All S17 values match `partition_test_summary.tsv`, `partition_test_units.tsv` and `partition_mc_sensitivity.tsv`
  (10 rows, 0 mismatches). One wording point: the note says the P range is over "repeated random seeds". For the GAME
  units, the 16 runs vary both the unit order and the seed (`07_partition_mc_sensitivity.py`).

## Outputs in this folder

- `old_new_values.tsv`: every changed value with file path.
- `retained_locus_check.tsv`: reproduction check.
- `partition_mc_sensitivity.tsv`: Monte-Carlo range of the partition P values.
- `label_sensitivity_9loci.csv`, `label_sensitivity_11_vs_9.tsv`: full vs 40-accession per locus.
- `inputs_before/`: pre-removal copies of the gitignored codon summaries (identical to the tracked S6 / S7 bodies),
  the minimum-detectable-F<sub>ST</sub> table and the five rebuilt figures.
- `gitignored_outputs/`: copies of the new gitignored outputs (codon summaries, the GAME6_sub02_chr7ortholog run
  with all five BUSTED starts, the 40-accession tables).
- `supermatrix/`: GAME-only supermatrices without GAME18, all HyPhy fits and `supermatrix_old_new.tsv`.
- `logs/`: run logs (local only; `logs/` is gitignored repo-wide).
