# NLR NB-ARC tree & expansion clades (Paper 2)

**Question.** How is the whole NLR repertoire partitioned phylogenetically, and
where are the lineage-specific expansions? Specifically: does the aethiopicum +
anguivi domestication lineage carry more private NLR expansion than the wild
rootstock donors (torvum, macrocarpon)?

**Inputs.**
- Best NB-ARC domain per NLR from the repertoire unit (07).
- NB-ARC backbone tree from the cluster (`nlr_tree`: best domain per NLR →
  MAFFT → trimAl → IQ-TREE, LG+F+R4, 1000 UFBoot + SH-aLRT). Pulled to
  `../../results/cluster_pull/nlr/tree/`:
  - `nlr_nbarc.treefile` — the tree (1,460 tips).
  - `nlr_tip_meta.tsv` — tip → species, gene, class (headerless; columns
    `tip, species, gene, class`).

**Scripts.**
- `../../scripts/16_nlr_nbarc_tree.R` — fan tree of the full repertoire, tips
  coloured by species, class ring, expansion clades highlighted → Fig9.
- `../../scripts/17_nlr_expansion_clades.R` — composition of the domestication-
  lineage expansion clades → Table6.
- `../../scripts/18_nlr_species_expansions.R` — per-species lineage-specific
  expansion burden under the same rule → Table7.

**Clade rule (shared by all three scripts).** A "maximal expansion clade" is an
internal node whose subtree has ≥ 8 tips and ≥ 80 % of tips from the focal
group, keeping only the outermost such node (nested candidates dropped). Fig9
and Table6 use focal group = {aethiopicum, anguivi}; Table7 applies the same
rule to each species alone so the four genomes are directly comparable.

**Outputs.**
- `results/figures/Fig9_nlr_nbarc_tree.{pdf,png,tiff}`.
- `results/tables/Table6_NLR_expansion_clades.tsv` + source_data `.csv`.
- `results/tables/Table7_NLR_species_expansions.tsv` + source_data `.csv`.

**Result headline.** Table6: 13 domestication-lineage clades, 178 tips (148 from
the aeth+ang lineage). Table7: aethiopicum, anguivi, and macrocarpon each form
0 species-private clades; only torvum forms private clades (3 clades, 28 tips,
24 torvum, 6.3 % of its NLRs). Read together: the expansion is **shared across
the aeth+ang lineage**, not cultivar-private to aethiopicum.

**Caveats.**
- The 80 %/8-tip thresholds are a definition, not a test; they set what counts
  as an "expansion clade." Report them explicitly whenever a clade count is
  cited, and check robustness before leaning hard on the exact number.
- A single-domain (NB-ARC) tree resolves deep repertoire structure but not
  fine within-family relationships; do not over-read shallow splits.
- `read.iqtree` internal-node labels are `SHaLRT/UFboot`; script 17 recovers
  both columns defensively across treeio versions. If support columns come back
  NA, check the treeio version before trusting a "low support" read.
