# Table 6 branch substitutions, rebuilt with a stated rule (2026-12-08)

Script: `scripts/table6_branch_substitutions.py` (MAFFT 7.526, Python 3.10, `eggplant-phase1`).
Tree (((S. aethiopicum, S. anguivi), S. macrocarpon), outgroup), amino-acid columns scored where all ingroup taxa
and every outgroup carry a residue. Outgroups as recorded for Table 6: S. torvum (GAME1, GAME2, GAME6, GAME11,
SGT1–3, from the published alignments), tomato Solyc07g062510 (GAME7), tomato UniProt A0A3Q7EZV4 (GAME18; fetched
from UniProt 2026-12-08, 391 aa), tomato Solyc12g006460 + potato XM_006351919 (GAME4 chr10 copy).

**Published rule** (`scripts/42_threeway_convergence.py`): Fitch parsimony with ties broken alphabetically. At a
site where the outgroup carries a third residue, the S. macrocarpon branch is charged only when its residue sorts
after the aeth+anguivi residue. The script reproduces the published counts exactly (column `fitch_alpha_mac`).

**Stated rule:** a change is placed on the S. macrocarpon branch only when the outgroup carries the aeth+anguivi
residue (`mac_branch_resolved`). Third-state sites (outgroup, aeth+anguivi and S. macrocarpon all different) need
two changes with three equally parsimonious ancestors; they are reported in their own column (`mac_third_state`)
and not counted. When S. aethiopicum and S. anguivi differ and each matches one of S. macrocarpon / outgroup, the
column is a tie (`aeth_anguivi_unresolved`).

| family | outgroup | published S. macrocarpon | resolved | third state | aeth+anguivi stem | S. aethiopicum terminal |
|---|---|---|---|---|---|---|
| GAME1 | S. torvum | 6 | **3** | 8 | 3 | 0 |
| GAME2 | S. torvum | 4 | 4 | 0 | 7 | 0 |
| GAME4 | tomato + potato | 13 | **11** | 6 | 12 | 0 (1 S. anguivi, 1 tie) |
| GAME6 | S. torvum | 3 | 3 | 0 | 4 | 0 |
| GAME7 | tomato | 4 | **2** | 6 | 8 | 0 |
| GAME11 | S. torvum | 1 | 1 | 0 | 3 | 0 |
| GAME18 | tomato | 5 | **4** | 1 | 0 | 0 |
| SGT1 | S. torvum | 1 | 1 | 1 | 7 | 0 |
| SGT2 | S. torvum | 0 | 0 | 0 | 4 | 1 |
| SGT3 | S. torvum | 3 | 3 | 0 | 3 | 0 |

Changes under the stated rule: GAME1 6 → 3, GAME4 13 → 11, GAME7 4 → 2, GAME18 5 → 4; total across the ten
families 40 → 32 resolved (published total 40, Table_P1_macrocarpon_substitutions_by_class.tsv) (+22 third-state sites). The S. aethiopicum terminal counts equal the published ones
(SGT2 1, all others 0). Per-site records: `sites.tsv`; aligned outgroup families: `<FAM>.aln.faa`.

## Added 2026-12-08: GAME9, the GAME4 chromosome-8 copies, and the original GAME4 alignment

| row | alignment and outgroup | resolved S. macrocarpon | third state | aeth+anguivi stem | published rule |
|---|---|---|---|---|---|
| GAME9 | `results/game9_locus/selection/GAME9.pep.aln.faa`, S. torvum | 5 | 0 | 1 | 5 (S33: 0 and 5) |
| GAME7 (corrected) | aeth/anguivi/mac true orthologs, tomato Solyc07g062510 | 2 | 6 | 8 | 4 |
| GAME4 chromosome-10 genes | tomato + potato | 11 | 6 | 12 | 13 |
| GAME4_chr8: chromosome-8 copies Solaet3_08g005700 / Solang8_08g006260 / Solmac3_08g005930 | S. torvum Soltor1_08g005850 (chr8 copy), from the GAME4 family alignment | 3 | 0 | 9 | 3 |
| GAME4_aug28: the 2026-08-28 alignment behind the earlier ("old") GAME4 codon results | S. torvum Soltor1_08g005850 | 1 | 26 | 2 | 9 |

The 2026-08-28 alignment (`game4_chr8_original/`, copied from the cluster project folder `game/selection/_pathway/GAME4/`) holds the
**chromosome-10** genes of S. aethiopicum, S. anguivi and S. macrocarpon (exact CDS matches to Solaet3_10g021600,
Solang8_10g021550, Solmac3_10g020950); only its S. torvum outgroup is the chromosome-8 paralog. With that paralog as
outgroup, 26 of the S. macrocarpon differences are third-state. Neither rule reproduces the earlier value of 14 from it.
S14 (`scripts/build_s14.py`) lists the GAME4 and GAME7 positions from `sites.tsv` in resolved and third-state blocks.
