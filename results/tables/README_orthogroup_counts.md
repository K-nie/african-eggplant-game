# Orthogroup counts: Table 2 vs Supplemental Figure S7 (2026-12-08)

OrthoFinder 3.1.2 (`data/orthofinder_out/Results_Aug19`) writes two orthogroup sets over the same 146,633 genes:
- **root hierarchical orthogroups (N0 HOGs)**, `WorkingDirectory/N0.ids.tsv`, which `Statistics_Overall.tsv`
  counts and Table 2 copies (`scripts/05_orthogroup_summary.py`): 34,348 orthogroups, 24,207 with all four
  species, 18,942 single-copy;
- **MCL orthogroups**, `Orthogroups/Orthogroups.GeneCount.tsv`, used by Supplemental Figure S7
  (`results/source_data/Fig2a_orthogroup_partition.csv`) and the single-copy supermatrix
  (`scripts/08_rq0_supermatrix_tree.py`): 34,335, 24,206 and 18,941.

No orthogroup was dropped. Thirteen MCL orthogroups are split into two root HOGs each by the gene-tree step
(`Table_orthogroup_MCL_vs_HOG.tsv`; `scripts/orthogroup_reconcile.py`). Among them, OG0001234 (3/1/2/2 genes in
aethiopicum/anguivi/macrocarpon/torvum) splits into HOG0000307 (2/0/1/1) and the single-copy HOG0000308 (1/1/1/1):
18,942 vs 18,941. OG0000171 (4/4/4/7) splits into two four-species HOGs: 24,207 vs 24,206.

| class | MCL orthogroups (Supplemental Figure S7, supermatrix) | root HOGs (Table 2) |
|---|---|---|
| single-copy core (1:1:1:1) | 18,941 | 18,942 |
| multi-copy core (all 4) | 5,265 | 5,265 |
| shared (2–3 genomes) | 9,481 | 9,493 |
| species-specific (1 genome) | 648 | 648 |
| total | 34,335 | 34,348 |

`Orthogroups_SingleCopyOrthologues.txt` (18,942) and `Single_Copy_Orthologue_Sequences/` follow the HOG set, but
their identifiers are `OG` numbers that do not index `Orthogroups.GeneCount.tsv`.
