# Per-analysis notes

One README per analytical unit. Each describes what the analysis asks, the
inputs it reads, the script(s) that run it, the artifacts it writes, and the
caveats a reader needs before trusting the output. The root `../../README.md`
holds the whole-pipeline view (layout, environments, full script/job tables);
these files zoom into a single unit.

Every unit maps to scripts in `../../scripts/` and outputs in `../../results/`.

| unit | scripts | main outputs | paper |
|---|---|---|---|
| [01_genome_summary](01_genome_summary.md) | `04` | Fig1, Table1, TableS1 | Shared |
| [02_orthology](02_orthology.md) | `02`, `05` | Fig2, Fig2c, Table2, Table2b | Shared |
| [03_species_tree_concordance](03_species_tree_concordance.md) | `06`, `08`, `15` | Fig3, Fig8 | Shared (RQ0) |
| [04_game_inventory](04_game_inventory.md) | `09` | Fig4, Table3 | Paper 1 |
| [05_game_phylogenetics](05_game_phylogenetics.md) | `11`, `12` | genetrees/, Table5 | Paper 1 |
| [06_game_synteny](06_game_synteny.md) | `13`, `14` | Fig6, Fig7 | Paper 1 |
| [07_nlr_repertoire](07_nlr_repertoire.md) | `10` | Fig5, Table4 | Paper 2 |
| [08_nlr_nbarc_tree](08_nlr_nbarc_tree.md) | `16`, `17`, `18` | Fig9, Table6, Table7 | Paper 2 |
| [09_resequencing_variants](09_resequencing_variants.md) | cluster only | reseq.snps.filtered.vcf.gz | Paper 1 & 2 |
| [10_nlr_load_metric](10_nlr_load_metric.md) | `33` | θ / TOST (RQ4) | Paper 2 |
| [11_nlr_lrr_selection](11_nlr_lrr_selection.md) | `34`, `35`, `36`, `37` (`38` planned) | nlr_clades.tsv, MEME/FUBAR sites (RQ5) | Paper 2 |
| [12_organ_frequency_contrast](12_organ_frequency_contrast.md) | `40`, `41` | Table_P1_organ_contrast, Fig_P1_organ_contrast_* | Paper 1 |
| [13_threeway_convergence](13_threeway_convergence.md) | `42` | Table_P1_convergence, Fig_P1_convergence_* | Paper 1 |
| [21_game_selection_scan](21_game_selection_scan.md) | `19`–`26`; cluster `game_pathway_relax`/`game_pathway_perfamily`/`game_selection_subtrees` | Fig10, P1S6, P1S7, selection_writeup | Paper 1 |
| [14_lead_enzyme_ddg](14_lead_enzyme_ddg.md) | `43`, `game_ddg_merge`; cluster `game_alphafold`/`game_ddg` | Table_P1_lead_enzyme_variants, Fig_P1_lead_enzyme_variants, game/ddg/scores | Paper 1 |
| [19_tajima_structure_sensitivity](19_tajima_structure_sensitivity.md) | `40` (reuses `33`) | nlr_tajima.{json,tsv}, nlr_cultivated_only_load.json | Paper 2 (RQ4 reviewer response) |

There is no `03` or `07` script — the numbering has gaps; the pipeline is not
strictly sequential.
