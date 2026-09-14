# GAME phylogenetics & cophylo (Paper 1)

**Question.** For each GAME/SGT gene, does the gene tree track the species tree,
or does it show duplication, loss, or incongruence that signals lineage-specific
pathway remodelling? This is the per-gene evolutionary detail behind the Fig4
inventory counts.

**Inputs.**
- GAME per-gene homology sets + IQ-TREE / RAxML-NG trees from the cluster
  (`game_homology`, `game_family_trees`, `genetree_batch`).
- The RQ0 species frame (unit 03) as the reference topology for congruence.

**Scripts.**
- `../../scripts/11_game_cophylo.py` — per-gene cophylo/tanglegram inputs and
  tree-congruence statistics → Table5.
- `../../scripts/12_ggtree_game_figures.R` — per-gene ggtree figures,
  tanglegrams, and the composite → `results/figures/genetrees/`.

**Outputs.**
- `results/tables/Table5_GAME_tree_congruence.{tsv,xlsx}` — per-gene gene-tree
  vs species-tree congruence.
- `results/figures/genetrees/*` — per-gene GAME trees, tanglegrams, composite.
- Intermediate cophylo inputs under `results/game_cophylo/`.

**Caveats.**
- Congruence statistics are sensitive to taxon sampling per gene family; a gene
  with missing copies in one genome will look incongruent for a sampling reason,
  not a biological one. Read Table5 with the per-gene tip counts in view.
- Tanglegrams are read qualitatively — they illustrate incongruence, they do not
  test it. The quantitative claim is the Table5 congruence column.
