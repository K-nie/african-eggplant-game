# Paper 1 supplementary data — parallel fruit and leaf domestication reshapes the steroidal glycoalkaloid pathway through regulatory divergence

Supplementary Data supporting Paper 1 (*Solanum aethiopicum* GAME steroidal-
glycoalkaloid pathway; "Parallel fruit and leaf domestication of a single wild eggplant
reshapes the steroidal glycoalkaloid pathway through regulatory rather than
protein-coding divergence"). Files are frozen copies of primary outputs under `results/tables/`,
`results/source_data/`, and `results/game_selection/`, renamed to the Supplementary
Data labels cited in the manuscript. Method, parameters, and tool versions live in
the per-analysis READMEs under `docs/analyses/` (01 genome summary, 02 orthology,
03 species-tree concordance, 04 GAME inventory, 05 GAME phylogenetics, 06 GAME
synteny, 12 organ-frequency contrast, 13 three-way convergence, 14 lead-enzyme
ΔΔG) and in `results/game_selection/_pathway/selection_writeup.md`.

## Files

### SupplementaryData_P1S1_genome_parity_busco.tsv
BUSCO annotation-completeness parity across the compared proteomes — guards the
comparative claims against assembly/annotation-quality artefacts. Source:
`results/tables/Table10_genome_parity.tsv` (README `docs/analyses/01`, BUSCO task).

### SupplementaryData_P1S2_orthogroup_per_species.tsv
Per-species orthogroup counts from OrthoFinder (the detail behind the main
orthogroup-partition table/figure). Source:
`results/tables/Table2b_orthogroup_per_species.tsv` (README `docs/analyses/02`).

### SupplementaryData_P1S3_game_tree_congruence.tsv
Per-gene gene-tree vs. species-tree congruence for the GAME/SGT family (RAxML-NG
vs. IQ-TREE topology agreement and gene-tree/species-tree concordance). Source:
`results/tables/Table5_GAME_tree_congruence.tsv` (README `docs/analyses/05`).

### SupplementaryData_P1S4_data_provenance.tsv
Data-source provenance and accession/version record for every genome, annotation,
and resequencing dataset used. Shared with Paper 2 (there labelled S5). Source:
`results/tables/TableS1_data_provenance.tsv`.

### SupplementaryData_P1S5_organ_contrast_per_snp.tsv
Per-SNP Gilo/Shum/anguivi allele frequencies, δ, and F_ST at the 11 GAME/SGT loci
(1,123 rows) — the granular data behind the per-gene organ-contrast table and its
figure panels. Source: `results/source_data/organ_contrast_per_snp.tsv`
(README `docs/analyses/12`).

### SupplementaryData_P1S6_selection_perfamily.tsv
Per-family RELAX (k, p) and BUSTED (p, BH q) results for the ten GAME/SGT families —
the full codon-selection battery summarised in the main selection figure. Source:
`results/game_selection/_pathway/perfamily_selection_summary.tsv`
(README `docs/analyses` game_selection; `selection_writeup.md`).

### SupplementaryData_P1S7_selection_subtree.tsv
Per-subtree RELAX/BUSTED/aBSREL results over the eleven ortholog-clean maximal
single-copy subclades — the finer-grain scan confirming the null localises and the
nominal GAME4 BUSTED signal does not reproduce on clean subclades. Source:
`results/game_selection/_pathway/subtree_selection_summary.tsv`.

### SupplementaryData_P1S8_convergence_bothchanged_sites.tsv
Site-level both-changed columns (substitution reconstructed on both the *S.
aethiopicum* and *S. macrocarpon* branches). The body is empty by result: K = 0, so
no shared-residue convergent site exists to test — the explicit negative-result
record behind the convergence analysis. Source:
`results/source_data/convergence_bothchanged_sites.tsv` (README `docs/analyses/13`).

## Supplementary figures
Per-gene GAME phylogenies, RAxML-NG/IQ-TREE tanglegrams, gene-tree/species-tree
tanglegrams, and the composite panel live under `results/figures/genetrees/`
(`GAME*_ggtree`, `GAME*_tangle_*`, `GAME_genetrees_composite`). These are the
per-gene backup for the main GAME phylogenetics figure; cite as Supplementary
Figures in the manuscript once the main-text figure order is fixed.
