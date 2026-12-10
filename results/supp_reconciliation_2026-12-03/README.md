# Supplementary-table reconciliation (2026-12-03)

Four reporting discrepancies surfaced when the manuscript numbers were recomputed from the
supplementary tables. Each was checked against the **source scripts**, not the manuscript.
This folder documents what the scripts show, which number is correct, and what was regenerated.
Regenerator: `scripts/reconcile_supp_tables_2026-12-03.py` (reads only committed artifacts; no
scratchpad; changes no manuscript text). Item 5 (label sensitivity) is a separate analysis.

## Item 1 — S24 bitscore margin  → number is RIGHT in the manuscript; S24 made reproducible

- **Source of the quoted figures:** `scripts/phase1b_pangenome/pg_a5c_margins.py` →
  `results/phase1b_pangenome/a5c_margins.json` (`a_margin_mismatches`: `frac_lt1pct` = 0.188,
  `median` = 0.1159). Definition: **margin = (bit_best − bit_syntenic) / bit_best**, over the
  **382 mismatches** (labels with ≥2 aeth copies, exactly one CONCORDANT syntenic copy,
  best-hit ≠ syntenic), using **full-precision** DIAMOND bitscores.
- **Correct numbers:** below 1% in **18.8% (72 of 382)**, **median margin 11.6%** (0.1159). ✓
- **Why S24 did not reproduce it:** S24 publishes `bit_syntenic`/`bit_best` **rounded to 1 dp**.
  Recomputing the same formula from the rounded columns gives 19.1% (73/382) — a one-row shift
  at the 1% boundary; the median is 11.6% either way. (The 17.54%/67 figure could not be
  reproduced from S24 by any denominator; the same formula on S24's bits gives 73.)
- **Fix (table):** added a full-precision `margin_pct` column to S24 (joined from
  `Table_A5c_margins.tsv`), so 18.8% (72/382) now reproduces directly from the published table.
- **Manuscript wording:** "The score margin between the two copies was below 1% in 18.8% of
  mismatches (72 of 382), with a median of 11.6%." (add "(72 of 382)" for traceability.)

## Item 2 — S24 syn_block_class vs S26/S27  → 358 is right; S24 column was STALE

- **Authoritative definition (358):** `pg_a6_copy_choice.py` builds the orthologous-mismatch set
  with `ORTH(syntenic)` = the syntenic copy's MCScanX block classed ORTHOLOGOUS by the **current**
  `Table_A5d_block_ks.tsv` (Ks cutoff 0.367). Reproducing that rule over the 382 mismatches gives
  **358 ORTHOLOGOUS** — matching S26 (`n_mismatch_orth` = 358, aethiopicum) and S27 (358 rows).
- **S24 was stale:** its stored `syn_block_class` gave **364** ORTHOLOGOUS. The disagreement is not
  6 genes but **36 rows** reclassified (netting −6): 21 stored-ORTHOLOGOUS are actually
  PARALOGOUS/NA, and 15 stored-PARALOGOUS/NA are actually ORTHOLOGOUS. S24's column predated the
  final A5d classification. (Over the whole 1385-row table, 226 `syn_block_class` cells were stale.)
- **The 36 reclassified mismatch rows** are listed in `item2_syn_block_class_changes.tsv`.
- **Fix (table):** recomputed `syn_block_class` for every S24 row from the current A5d +
  collinearity. S24 now gives 358 ORTHOLOGOUS over the 382 mismatches — S24, S26, S27 agree.
- **Manuscript wording:** no change — 358 is already used throughout and is correct.

## Item 3 — GAME4 gene-tree tip count  → tree has 16 tips; Methods wording is wrong

- The gene-tree congruence tree (`results/game_cophylo/GAME4_cophenetic_iqtree.tsv`, the basis of
  Table 4 and S3) has **16 taxa**: `REF_GAME4_Slyc` (tomato) + the 15 eggplant-clade copies
  (5 aeth / 4 ang / 5 mac / 1 tor = Table 3's 5/4/5/1). `RF_max` 26 = 2(16−3) confirms 16 tips.
- **Absent sequence:** **potato GAME4 (XP_006351981.1)**. `scripts/11_game_cophylo.py` builds each
  family tree from the orthogroup's eggplant members plus a **single tomato reference**, rooted on
  it; potato is never in the congruence trees. Potato (and tomato) appear only in the *separate*
  17-tip GAME4-identity tree (`results/game4_identity/og0000319.treefile`), a different analysis.
- **No table change.** **Corrected Methods wording:** "…the tree contains all 15 eggplant-clade
  members of the orthogroup together with the tomato GAME4 reference (NP_001352903.1), 16 tips."
  (Drop the claim that potato is in this tree. If both references are wanted, that is the 17-tip
  game4_identity tree, which is a distinct supplementary analysis — not Table 4 / S3.)

## Item 4 — stale GAME7 row in S3  → S3/P1S3 regenerated from the corrected run

- Authoritative `results/tables/Table5_GAME_tree_congruence.tsv` (regenerated 2026-11-07, from the
  corrected GAME7 run: S. torvum copy dropped, 3 eggplant taxa polarised with tomato) gives GAME7:
  **4 taxa, aln 519, trim 518, RF_max 2** — matching manuscript Table 4.
- `S3_Dataset.tsv` and the three `SupplementaryData_P1S3_*` copies were **stale** (GAME7 5 / 520 /
  512 / RF_max 4). **Every other row already matched Table5.**
- **Fix (table):** re-derived S3_Dataset.tsv and all P1S3 copies from Table5. Confirmed only the
  GAME7 row changed; the other nine families are byte-identical to before.
- **Manuscript wording:** no change needed if the text cites Table 4's values; S3 now matches.

## Files regenerated

| file | change |
|---|---|
| `docs/manuscript/PLOS_supporting_datasets/S24_Dataset.tsv` | item 1 (+`margin_pct`) and item 2 (`syn_block_class` recomputed) |
| `docs/manuscript/PLOS_supporting_datasets/S3_Dataset.tsv` | item 4 (GAME7 row) |
| `results/supplementary/paper1/SupplementaryData_P1S3_game_tree_congruence.tsv` | item 4 |
| `docs/manuscript/upload_v2/supplementary_data/SupplementaryData_P1S3_game_tree_congruence.tsv` | item 4 |
| `submission/paper1/supplementary/data/SupplementaryData_P1S3_game_tree_congruence.tsv` | item 4 |

CSV copies of the changed tables are in this folder (`*_regenerated.csv`). No manuscript text was
edited — recommended wording is above.

## Tool versions / inputs

Python 3.12.3. Inputs (all committed): `Table_A5c_margins.tsv`, `a5c_margins.json`,
`Table_A5d_block_ks.tsv`, `aeth_tomato.collinearity`, `Table5_GAME_tree_congruence.tsv`,
`GAME*_cophenetic_iqtree.tsv`. Source scripts referenced: `pg_a5c_margins.py`,
`pg_a6_copy_choice.py`, `pg_a5d_block_ks.py`, `pg_s24_fulllen_hmm_apply.py`, `11_game_cophylo.py`.
