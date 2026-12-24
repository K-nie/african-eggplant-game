# Results folders

Each folder holds the derived tables, source data and run logs of one analysis. Scripts are in `scripts/` unless a path is given.

| Folder | Content | Written by |
|---|---|---|
| `tables/` | Summary tables of all analyses, as TSV | most numbered scripts |
| `source_data/` | Per-figure source data, curated anchor files, per-SNP and per-gene tables | most numbered scripts |
| `figures/` | Input tables for the chromosome maps and the power table. Figure files are not distributed. | `fig1_rideogram.R`, `fig1_assemble.py` |
| `rnaseq_gilo/` | Salmon quantification of the organ RNA-seq libraries | `55_gilo_rnaseq_tissue_atlas.py` |
| `game4_identity/` | Gene tree, alignments and read counts used to identify GAME4 | `59_game4_identity.py`, `64_game4_macsubs_outgroup.py`, `71_game4_shared_sites.py` |
| `game4_paralogs/` | Sequences, motifs and pocket residues of the GAME4 paralogs | `game4_paralog_residues_01` to `06` |
| `game4_polarize/` | Polarized differences between the GAME4 orthologs and the RNA-seq check of the *S. macrocarpon* gene model | `game4_polarize.py`, `game4_mac_rnaseq_check.py` |
| `mappability_game4/` | Simulated read mappability at the two GAME4 copies | `mappability_game4_simulate.py` |
| `game9_locus/` | Population contrast, matched nulls, PBS and codon tests for GAME9 | `game9_*.py` |
| `table6_branch_subs/` | Branch substitution counts for the nine pathway loci | `table6_branch_substitutions.py` |
| `power_analysis/` | Simulation parameters, HyPhy logs and the power tables | `power_*.py`, `cluster/offload_20261207/power.*` |
| `phase1b_pangenome/` | Genome-wide audit of best-hit and syntenic copies, with expression and copy-number tables across the pangenome | `phase1b_pangenome/` |
| `phase1_anchor/` | Reference sequences, alignments and trees for GAME8, GAME25, GAME31 and E8 | `phase1_newgenes/`, `phase1b_pangenome/` |
| `phase1_newgenes/` | Codon tests and within-species variation for the additional pathway genes | `phase1_newgenes/` |
| `phase2_organ_newloci/` | Population contrast at the additional pathway loci | `92_phase2_organ_contrast_newloci.py`, `93_phase2_organ_qc_newloci.py` |
| `game_phylocorrect/` | Phylogenetic correction of the copy-number departures | `46_game_phylocorrect.R`, `47_game_phylocorrect_figure.py` |
| `protein_features/` | Protein features of the pathway genes | `77_protein_features.py` |
| `metabolomics/` | Glycoalkaloid features mined from MetaboLights study MTBLS14440 | `58_mtbls14440_sga_mining.py` |
| `nlr_load/` | Diversity and load statistics of the NLR genes (companion analysis) | `33_nlr_load_metric.py`, `39_nlr_sfs.py`, `40_tajima_structure.py` |
| `game17_18_orthology/` | Orthology check of the GAME17 and GAME18 loci: reciprocal best hits, gene tree and synteny | `game17_18_orthology/` |
| `pathway_ortholog_audit/` | The same three tests for every pathway locus and GAME9 (`audit_summary.tsv`) | `pathway_ortholog_audit/` |
| `game17_18_removal/` | Recomputation of the pathway analyses on the nine loci, with the record of changed values | `game17_18_removal/` |
| `game2_torvum_chr7/` | GAME2 codon tests with the syntenic *S. torvum* copy | `game17_18_removal/23_game2_torvum_chr7.sh` |
