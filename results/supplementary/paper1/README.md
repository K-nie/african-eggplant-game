# Paper 1 supplementary data — parallel fruit and leaf domestication reshapes the steroidal glycoalkaloid pathway through regulatory divergence

Supplementary Data supporting Paper 1 (*Solanum aethiopicum* GAME steroidal-
glycoalkaloid pathway; "Parallel fruit and leaf domestication of a wild eggplant
reshapes the steroidal glycoalkaloid pathway through regulatory divergence"). Files are frozen copies of primary outputs under `results/tables/`,
`results/source_data/`, and `results/game_selection/`, renamed to the Supplementary
Data labels cited in the manuscript. Method, parameters, and tool versions live in
the per-analysis READMEs under `docs/analyses/` (01 genome summary, 02 orthology,
03 species-tree concordance, 04 GAME inventory, 05 GAME phylogenetics, 06 GAME
synteny, 12 organ-frequency contrast, 13 three-way convergence, 14 lead-enzyme
ΔΔG) and in `results/game_selection/_pathway/selection_writeup.md`.

**Formatting note (2026-09-22):** integer count columns in the shipped tables were
normalized from float display (`39435.0`) to clean integers (`39435`) via
`scripts/58_normalize_integer_columns.py`. The pass is value-preserving and touches
only genuine count columns — gene / mRNA / transcript / protein counts in Table 1
(`Table1_genome_annotation_summary`) and SupplementaryData_P1S1
(`Table10_genome_parity`). Decimal columns (assembly size in Mb, GC %, N50, BUSCO %,
bootstrap means, cophenetic *r*, Grantham, ΔΔG, pLDDT, orthogroup percentages) keep
their decimals for column consistency.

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

### Numbered robustness-control figures (S4–S7)
The four Phase-3 robustness controls, cited inline in Results §3.6 and §3.8. They follow
the three existing supplementary figures S1 (per-gene GAME trees), S2 (per-enzyme folds),
S3 (metabolite structures):

- **Supplementary Figure S4** — `results/figures/Fig_P1_organ_contrast_bootstrap.{pdf,png}`.
  Block-bootstrap CIs and organ-partition sign-stability on the GAME/SGT organ contrast
  (10,000 SNP-within-gene resamples). README `docs/analyses/16`.
- **Supplementary Figure S5** — `results/figures/Fig_P1_structure.{pdf,png}`.
  Genome-wide LD-thinned PCA + VanRaden kinship on the 54 accessions, with genome-wide
  Gilo–Shum F_ST 0.17. README `docs/analyses/17`.
- **Supplementary Figure S6** — `results/figures/Fig_P1_matched_nulls.{pdf,png}`.
  SNP-count-matched, LD-preserving F_ST null (A) and length-proportional coding-burden
  null (B). README `docs/analyses/18`.
- **Supplementary Figure S7** — `results/figures/Fig_P1_coding_burden_rate_null.{pdf,png}`.
  Rate-aware coding-burden null that corrects S6B for among-family substitution-rate
  heterogeneity: GAME4's expectation rises from 3.69 to 9–10.5 and the observed 14 falls
  within chance (P = 0.14; marginal 0.049 on a shallow-branch proxy). README `docs/analyses/19`.

### Figures reclassified from main text (S8–S14)
The 17→10 main-display consolidation (script `scripts/57_figure_renumber.py`, run
2026-09-22) moved seven detail/support figures out of the main text into the
Supplementary rather than nesting them as panels — most sources already carry their
own baked-in A/B/C panel letters, so stacking them would collide. The kept ten were
renumbered 1–10 in both manuscript bodies; the seven below became S8–S14. Submission
copies (PDF + PNG) are frozen under
`submission/paper1/supplementary/figures/moved_from_main/`; the live sources stay in
`results/figures/`:

- **Supplementary Figure S8** — `results/figures/Fig8_gcf_concordance.{pdf,png}`.
  Gene- and site-concordance decomposition of the species tree (was main Fig 3).
- **Supplementary Figure S9** — `results/figures/Fig2_orthogroup_summary.{pdf,png}`
  + `results/figures/Fig2c_orthogroup_upset.{pdf,png}`. OrthoFinder orthogroup
  partition of the four primary-isoform proteomes (was main Fig 4; two source panels).
- **Supplementary Figure S10** — `results/figures/Fig11_game_copynumber.{pdf,png}`.
  GAME/SGT copy-number and presence–absence across the four genomes (was main Fig 6).
- **Supplementary Figure S11** — `results/figures/Fig7_GAME4_cyp72_neighbourhood.{pdf,png}`.
  GAME4 chromosome-8 cytochrome P450 neighbourhood (was main Fig 9).
- **Supplementary Figure S12** — `results/figures/Fig_P1_lead_enzyme_variants.{pdf,png}`.
  Lead-enzyme substitutions on the macrocarpon route (was main Fig 12).
- **Supplementary Figure S13** — `results/figures/Fig_P1_lead_enzyme_ddg.{pdf,png}`.
  Two-predictor folding-stability (ΔΔG) screen of the macrocarpon substitutions
  (was main Fig 13).
- **Supplementary Figure S14** — `results/figures/Fig_P1_game_copynumber_phylo.{pdf,png}`.
  Copy-number departures mapped onto the species tree by parsimony (was main Fig 17).

### Per-gene phylogenetic backups
Per-gene GAME phylogenies, RAxML-NG/IQ-TREE tanglegrams, gene-tree/species-tree
tanglegrams, and the composite panel live under `results/figures/genetrees/`
(`GAME*_ggtree`, `GAME*_tangle_*`, `GAME_genetrees_composite`). These are the
per-gene backup for the main GAME phylogenetics figure; cite as Supplementary
Figures in the manuscript once the main-text figure order is fixed.

## Internal-only artefacts (not shipped as SI)

### Gilo RNA-seq tissue atlas
`results/tables/Table_P1_gilo_tissue_expression.tsv` and
`results/figures/Fig_P1_gilo_tissue_expression.{pdf,png}` — the within-Gilo GAME/SGT
tissue atlas (10 PRJNA523664 Gilo RNA-seq runs; salmon TPM per organ). README
`docs/analyses/20`. **Deliberately kept internal: not a Supplementary Figure or
Supplementary Data item, and not cited as one in the manuscript.** The atlas is a
within-genotype descriptive record (one Gilo genotype, no Shum comparator, thin
unbalanced replication) that cannot test the fruit-vs-leaf regulatory reading; it
enters the paper only as the §5 Limitations paragraph and the matched §6
Future-directions sentence (prose), not as a display item. The table and figure back
that limitation's numbers and stay in the reproducibility tree.
