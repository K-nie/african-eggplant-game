# GAME inventory (Paper 1)

**Question.** How many copies of each GAME / SGT steroidal-glycoalkaloid pathway
gene does each genome carry? This copy-number matrix is the entry point for the
organ-targeted-domestication story: where the pathway expanded, contracted, or
held steady across the four genomes relative to tomato.

**Inputs.**
- Orthogroup assignments from the orthology unit (02).
- Curated tomato anchors in
  `../../results/source_data/GAME_tomato_anchors.tsv`. Each GAME/SGT gene's
  tomato ortholog was read from the aethiopicum best-hit member's GFF
  `sollyc4.0_ID` field — **not** guessed. GAME11 has no assigned tomato
  ortholog and is recorded as NA.
- GAME per-gene homology + trees from the cluster (`game_fetch_refs`,
  `game_homology`, `game_family_trees`) used to confirm membership.

**Script.** `../../scripts/09_game_inventory.py`.

**Outputs.**
- `results/tables/Table3_GAME_inventory.{tsv,xlsx}` — per-gene × per-species
  copy-number matrix.
- `results/figures/Fig4_game_inventory.{pdf,png,tiff}` — inventory heatmap with
  confirmation-tree support.

**Caveats.**
- Copy number is an annotation-and-orthology product; a fragmented gene model
  can split one gene into two counts or merge two into one. Confirmation trees
  (cluster `game_family_trees`) are the check against spurious counts.
- The anchor table is curated by hand and is the authority for tomato
  orthology; do not regenerate tomato assignments by automated best-hit alone.
- Table3 is the inventoried subset. The broader Paper 1 candidate set is a
  superset — some candidates (e.g. GAME8/12/25) are discussed but not in the
  copy-number matrix. Keep that distinction when citing counts.
