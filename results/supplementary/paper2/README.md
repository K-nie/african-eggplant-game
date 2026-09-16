# Paper 2 supplementary data — NLR arsenal load and LRR-surface selection

Supplementary Data and Supplementary Figure for Paper 2 (*Solanum aethiopicum* NLR
arsenal; "An expanded plant immune-receptor arsenal did not escape the cost of
domestication but aims its diversity at the pathogen-recognition surface"). S1–S4 back
the RQ5 recognition-surface selection analysis and derive from the canonical `--call
either` Stage C run (script `scripts/38_lrr_surface_map.py`, 2026-09-13); S5 records
data provenance; S6 backs the RQ4 deleterious-load analysis and derives from the
reproducible 2026-09-16 load run (`scripts/33_nlr_load_metric.py`). Method, parameters,
tool versions, and caveats are in `docs/analyses/11_nlr_lrr_selection.md` (RQ5) and
`docs/analyses/10_nlr_load_metric.md` (RQ4); the drafted Results/Discussion are in
`docs/manuscript/paper2_manuscript.md`.

These are frozen copies of the primary outputs under `results/nlr_selection/` (S1–S4)
and `results/nlr_load/` (S6), renamed to the Supplementary Data labels cited in the
manuscript and held in `results/supplementary/paper2/`. Regenerate the RQ5 primaries
with `python scripts/38_lrr_surface_map.py` (no arguments = `--call either`) and the
RQ4 primary with `python scripts/33_nlr_load_metric.py --sesoi 0.1 --outdir results/nlr_load`.

## Files

### SupplementaryData_S1_lrr_enrichment.tsv
Per-clade enrichment tests, one row per NLR clade (51 clades) plus a leading
parameter-comment line, a p-value legend comment, and three `# AGGREGATE` lines (T1,
T2, T3) carrying the family-level pooled 2×2 tables, pooled and CMH odds ratios,
leave-one-clade-out CMH OR range, and the clade-level Wilcoxon signed-rank / sign /
BH / binomial-enrichment summaries reported in Table 1.
Columns: `clade`, `rep` (representative receptor ID folded for the clade),
`nb_arc_end` (NB-ARC domain end residue = architectural LRR boundary), `n_mapped`
(codon columns confidently placed on structure), `n_selected` (MEME or FUBAR calls),
`n_lrr`, `n_lrr_surface`, `pfam_lrr_res` (Pfam-annotated LRR residues, for reference
only — not used to draw the boundary), then per-test odds ratios and p-values:
`T1_or/T1_p/T1_p2` (LRR region vs. rest), `T2_or/T2_p/T2_p2` (exposed vs. buried
within LRR), `T3_or/T3_p/T3_p2` (LRR-exposed surface vs. rest). `*_p` = one-sided
(arms-race direction); `*_p2` = two-sided (primary).

### SupplementaryData_S2_clade_selection_summary.tsv
Per-clade selection load (51 clades). Columns: `clade`, `n_sites` (testable codon
columns in the clade alignment), `n_meme` (MEME episodic-selection calls), `n_fubar`
(FUBAR pervasive-selection calls), `n_either` (union), `n_concordant` (MEME ∩ FUBAR),
`frac_selected` (`n_either` / `n_sites`).

### SupplementaryData_S3_selected_sites.tsv
Individual selected codon columns (2,214 rows). Columns: `clade`, `aln_site`
(alignment column index), `meme_pvalue`, `fubar_post` (FUBAR posterior probability),
`meme_sel`, `fubar_sel`, `concordant` (0/1 flags).

### SupplementaryData_S4_lrr_surface_sites.tsv
Full per-residue structure mapping for every testable codon column placed on a model
(38,177 rows). Columns: `clade`, `aln_site`, `rep_residue` (residue index in the
folded representative), `resname`, `plddt` (AlphaFold2 per-residue confidence),
`rsasa` (relative solvent-accessible surface area, Shrake–Rupley / Tien 2013 maxASA),
`in_lrr` (C-terminal of NB-ARC), `exposed` (rSASA ≥ 0.20), `lrr_surface`
(`in_lrr` AND `exposed`), `in_pfam_lrr`, `selected`, `meme_sel`, `fubar_sel`,
`concordant`.

### SupplementaryData_S5_data_provenance.tsv
Data-source provenance and accession/version record for every genome, annotation,
and resequencing dataset used. Shared with Paper 1 (there labelled P1S4). Source:
`results/tables/TableS1_data_provenance.tsv`.

### SupplementaryData_S6_nlr_load_per_gene.tsv
Per-gene NLR deleterious-load record backing the RQ4 πN/πS contrast and TOST
equivalence test (main-text Figure 2). One row per gene for the 384-gene NLR
complement and its 1,715 matched controls (2,099 rows); the 36,773 non-matched
candidate-pool genes in the full scored table are omitted here. Columns: `gene`,
`gene_class` (NLR / control), `matched_to` (for a control, the NLR it matches),
per-gene `piN`, `piS`, `ratio`, Nei–Gojobori `N_sites` / `S_sites`, diversity
numerators `piN_num` / `piS_num`, `length`, `gc`, `chrom`, `start`, and `mism` (SNPs
discarded on reference-codon mismatch). Source: `results/nlr_load/nlr_load_per_gene.tsv`
(filtered to NLR + control), from the reproducible 2026-09-16 determinism-fixed run.

## Supplementary Figure

**Supplementary Figure S1** (`FigS1_clade_fold_selection_overview.pdf/.png`) —
per-clade AlphaFold2 model confidence (mean pLDDT), fraction of codon columns under
selection, and share of selected residues on the LRR-exposed surface. Build:
`python scripts/39_supp_clade_overview.py`.
