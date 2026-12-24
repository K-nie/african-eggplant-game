# GAME17 and GAME18 orthology check, S7 subtree labels, label-audit mismatch categories (2026-12-18)

Analysis only. No manuscript file, supplemental table or existing result was changed.

## Question

The loci used as GAME17 (Solaet3_07g008740) and GAME18 (Solaet3_12g007260) were chosen as best DIAMOND hits to the
tomato proteins at 64.5% and 60.3% identity. The GAME18 locus carries the ITAG label Solyc02g065670, which is not
tomato GAME18. Do true orthologs of tomato GAME17 and GAME18 exist in *S. aethiopicum*, *S. anguivi*,
*S. macrocarpon* and *S. torvum*? Tasks 2 and 3 are two table checks done alongside.

## Answer in one paragraph

No eggplant-clade genome has an ortholog of tomato GAME17 (Solyc07g043480) or GAME18 (Solyc07g043500). In all four
genomes the chromosome-7 block collinear with the tomato GAME cluster holds GAME2, GAME11, GAME6 and GAME1 and has no
gene, annotated or unannotated, at the GAME17 or GAME18 position. The GAME17 candidates are tandem paralogs at the
Solyc04g008310 locus. Their reciprocal best hit is Solyc04g008310, and in the gene tree they fall outside the GAME17
lineage (90.3/99). The GAME18 candidates on chromosome 12 are orthologs of Solyc02g065670, so their ITAG label is
correct for the gene. They lie collinear with Solyc05g055343 and group with Solyc02g065670 and Solyc05g055343 to the
exclusion of Solyc07g043500 (95.7/100). Against ITAG4.0 they look like reciprocal best hits of GAME18 only because the
ITAG4.0 Solyc02g065670 model is truncated (317 aa). With the full-length model (UniProt A0A3Q7EZV4, 391 aa) their
reverse best hit is Solyc02g065670.

## Inputs

| input | path | note |
|---|---|---|
| tomato proteome and annotation | `data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta`, `ITAG4.0_gene_models.gff` | ITAG4.0 |
| eggplant-clade proteomes and annotations | `data/genomes/{aethiopicum,anguivi,macrocarpon,torvum}/S*_proteins.fasta`, `S*_genes.gff3` | all isoforms |
| genome assemblies (blastx check) | `data/genomes/<sp>/S<sp>.fasta` | |
| GAME query proteins | `results/cluster_pull/game/ref/game_refs.faa`, `game_refs_supp.faa` | NCBI RefSeq; GAME17 = XP_004243637.1, GAME18 = XP_004243636.1 |
| full-length Solyc02g065670 | `results/table6_branch_subs/tomato_GAME18_A0A3Q7EZV4.faa` | UniProt A0A3Q7EZV4, 391 aa (provenance in `docs/analyses/37_table_sync_game18_accession.md`) |
| orthogroups | `data/orthofinder_out/Results_Aug19/Orthogroups/Orthogroups.tsv` | OrthoFinder 3.1.2; OG0031951, OG0029049 |
| MCScanX vs ITAG4.0 (existing, not re-run) | aethiopicum `docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity`; others `results/phase1b_pangenome/_label_audit_inputs/mcx_<sp>/<sp>.collinearity` | the chain-C inputs used for the paper label audit (`results/phase1b_pangenome/README_label_audit_fix.md`) |
| best-hit ortholog list | `results/cluster_pull/game/out/game_besthit.tsv`, `game_besthit_supp.tsv` | Task 2 reference |
| S7 | `docs/manuscript/PLOS_supporting_datasets/S7_Dataset.tsv` | Task 2; subtree members from `results/game_selection/<fam>/subtrees/<sub>/<sub>.tips.txt` |
| label-choice audit | `results/phase1b_pangenome/Table_A5c_margins.tsv` | Task 3; byte-identical to chain C `_chains/C/res/Table_A5c_margins.tsv` |

## Software

All from conda env `eggplant-phase1` except R: DIAMOND 2.2.5, SeqKit 2.13.0, MAFFT 7.526, trimAl 1.5.rev1,
IQ-TREE 3.1.3. Figure: R 4.5.3, ggtree 4.0.5, treeio 1.34.0, ggplot2 4.0.5, ape 5.8.1 (env `asrfig_r45_ggtree405`).
Python 3 standard library for the summary scripts.

## Commands (run from `analysis/`, in this order)

```bash
S=scripts/game17_18_orthology; R=results/game17_18_orthology
export DIAMOND=diamond SEQKIT=seqkit
# longest isoform per gene (ties: first seen); headers = gene ID
python3 $S/01_longest_isoforms.py data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta $R/proteomes/tomato.faa tomato
for g in aethiopicum anguivi macrocarpon torvum; do python3 $S/01_longest_isoforms.py data/genomes/$g/S${g}_proteins.fasta $R/proteomes/$g.faa x; done
for g in tomato aethiopicum anguivi macrocarpon torvum; do $DIAMOND makedb --in $R/proteomes/$g.faa -d $R/proteomes/$g --quiet; done
# 1a
cat results/cluster_pull/game/ref/game_refs.faa results/cluster_pull/game/ref/game_refs_supp.faa | sed -E 's/^>([^|]+)\|(\S+).*/>\1|\2/' > $R/1a_ref_check/game_refs_all.faa
$DIAMOND blastp --very-sensitive -q $R/1a_ref_check/game_refs_all.faa -d $R/proteomes/tomato --max-target-seqs 5 -e 1e-5 \
  --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --quiet -o $R/1a_ref_check/refs_vs_itag4.tsv
# 1b
bash $S/02_rbh.sh; python3 $S/03_rbh_table.py; bash $S/02b_rbh_fulllength_sensitivity.sh
# 1c (round 1, then round 2 with added tomato partners)
bash $S/04_tree_set.sh; grep '>' $R/1c_tree/set.faa | sed 's/>//' > $R/1c_tree/ids_set_round1.txt
python3 $S/04b_collinear_partners.py
bash $S/04_tree_set.sh; bash $S/05_tree.sh
Rscript $S/08_tree_figure.R
# 1d
python3 $S/06_synteny.py; bash $S/07_interval_blastx.sh
# 1f, Task 2, Task 3
python3 $S/09_consequence_inventory.py; python3 $S/10_s7_label_check.py; python3 $S/11_mismatch_categories.py
```

Key parameters: DIAMOND `blastp --very-sensitive -e 1e-5` (forward and reverse; 25 targets kept, top 5 reported;
identity and coverage from the top-scoring HSP of each pair); MAFFT `--localpair --maxiterate 1000` (L-INS-i);
trimAl `-automated1`; IQ-TREE `-m MFP -B 1000 -alrt 1000 --seed 20261218`, rooted on Solyc11g010760.

## 1a. Tomato reference genes

`1a_ref_check/refs_vs_itag4.tsv`. Both queries are as expected.

| query | ITAG4.0 gene | identity | query coverage | subject coverage | length |
|---|---|---|---|---|---|
| GAME17 XP_004243637.1 | Solyc07g043480 | 100% | 100% | 100% | 456 aa |
| GAME18 XP_004243636.1 | Solyc07g043500 | 100% | 100% | 100% | 441 aa |

The other GAME queries map to GAME1 = Solyc07g043490, GAME2 = Solyc07g043410, GAME6 = Solyc07g043460 and
GAME11 = Solyc07g043420 (all 100%). Solyc02g065670 is not among the top 5 tomato hits of GAME18 (the fifth is
Solyc05g005930, 51.2%).

## 1b. Reciprocal best hits

Longest-isoform proteomes: tomato 34,075 genes, aethiopicum 38,872, anguivi 39,937, macrocarpon 37,669,
torvum 39,547. Full top-5 lists each way: `1b_rbh/top5_both_directions.tsv`. Summary: `1b_rbh/rbh_summary.tsv`.

| gene | species | best forward hit | identity | qcov / scov | bits | reverse best hit (bits) | bits back to query | RBH |
|---|---|---|---|---|---|---|---|---|
| GAME17 | aethiopicum | Solaet3_07g008740 | 64.5 | 99.1 / 95.5 | 577 | Solyc04g008310 (625) | 577 | no |
| GAME17 | anguivi | Solang8_07g008430 | 64.5 | 99.1 / 95.5 | 577 | Solyc04g008310 (625) | 577 | no |
| GAME17 | macrocarpon | Solmac3_04g007640 | 60.1 | 99.3 / 95.9 | 516 | Solyc04g008310 (827) | 514 | no |
| GAME17 | torvum | Soltor1_04g008260 | 59.1 | 99.3 / 96.0 | 516 | Solyc04g008310 (859) | 515 | no |
| GAME18 | aethiopicum | Solaet3_12g007260 | 60.3 | 99.1 / 92.7 | 501 | Solyc07g043500 (512) | 512 | yes |
| GAME18 | anguivi | Solang8_12g006750 | 57.6 | 99.1 / 97.8 | 489 | Solyc07g043500 (499) | 499 | yes |
| GAME18 | macrocarpon | Solmac3_12g006910 | 60.1 | 99.1 / 97.7 | 503 | Solyc07g043500 (514) | 514 | yes |
| GAME18 | torvum | Soltor1_04g028260 | 54.9 | 96.8 / 95.0 | 460 | Solyc11g007480 (731) | 467 | no |

Margins are small. The GAME18 reverse hits beat the next tomato gene (Solyc11g007470) by 15 to 16 bits. In the
reverse search the truncated ITAG4.0 Solyc02g065670 model (317 aa) gives the highest identity to the chr12 genes
(65.9 to 70.1%) but ranks 7th by bitscore for all three because it covers only query residues ~100 to 440.

**Sensitivity (`02b_rbh_fulllength_sensitivity.sh`, `1b_rbh/rev_vs_itag4_fulllen065670.tsv`).** The 317-aa
Solyc02g065670 model was replaced with the full-length UniProt A0A3Q7EZV4 (391 aa). The reverse best hit of all three
chr12 genes then becomes Solyc02g065670: aethiopicum 552 vs 512 (Solyc07g043500), anguivi 538 vs 499, macrocarpon
551 vs 514. The GAME18 RBH result depends on the truncated tomato model. The torvum result is unchanged
(Solyc11g007480).

## 1c. Gene tree

Sequences (`1c_tree/set.faa`, 110 tips):
- tomato GAME1 (Solyc07g043490), GAME2 (Solyc07g043410), GAME17, GAME18, Solyc07g043450 and Solyc02g065670 (ITAG4.0
  model) as requested;
- all eggplant-clade members of OG0031951 (Solaet3_07g008740, Solang8_07g008430) and OG0029049 (Solaet3_12g007260,
  Solang8_12g006750, Solmac3_12g006910);
- the top 10 forward hits per query per species from 1b (80 distinct sequences; all five OG members are among them);
- outgroup Solyc11g010760 (474 aa; a tomato UGT at 36.1% identity to GAME17 and 32.6% to GAME18). Its closest tip,
  Solyc05g051360 (71.8%, added in round 2 as a collinear partner), falls with it at the root.

**Additions to the requested set (deviations):**
1. the full-length Solyc02g065670 (UniProt A0A3Q7EZV4) as an extra tip beside the ITAG4.0 model;
2. the top 5 tomato reverse hits of each best forward hit (Solyc04g008310, 04g008330, 04g016210, 04g016230,
   03g071850, 05g005930, 11g007460, 11g007470, 11g007480). Without the tomato genes that out-score GAME17 and GAME18
   on the way back, eggplant paralogs have no tomato counterpart in the tree and are pulled toward GAME17/GAME18;
3. round 2 (`04b_collinear_partners.py`): every tomato gene collinear (existing MCScanX blocks) with any eggplant tip,
   plus the 1a top-5 tomato hits of GAME17 and GAME18, kept if homologous to GAME17 or GAME18 (bitscore ≥ 100; all
   13 kept, `1c_tree/ids_tomato_added_partners.tsv`). This was added after round 1 placed Solmac3_12g003900 next to
   GAME17. Its collinear tomato partner, Solyc05g053120, was missing from the round-1 set.

Round 1 (97 tips) is kept in `1c_tree/round1/`. Round 2 is the reported tree.

Alignment: 110 sequences; after trimAl -automated1, 376 columns (336 parsimony-informative). Best model (BIC):
Q.PLANT+I+G4. Support is SH-aLRT / UFBoot.

| clade | support | reading |
|---|---|---|
| Solyc07g043480 (GAME17) + Solyc07g043450 | 100/100 | 043450 is a 252-aa fragment of the GAME17 lineage |
| Solmac3_12g003900 + Solyc05g053120 + Solyc05g053400 | 100/100 | macrocarpon ortholog of the tomato chr5 pair, not GAME17 |
| GAME17 + 043450 + the chr5 pair + Solmac3_12g003900 | 90/96 | |
| that clade + Solaet3_07g008740 + Solang8_07g008430 | 90.3/99 | the aeth/ang candidates branch outside the GAME17 lineage |
| Solyc04g008310 + Solaet3_07g008750 + Solang8_07g008440 + Solmac3_04g007640 + Soltor1_04g008260 | 95/100 | the mac and tor GAME17 candidates are Solyc04g008310 orthologs |
| Solyc02g065670 (both models) + Solaet3_12g007260 + Solang8_12g006750 + Solmac3_12g006910 | 8.4/68 | weak, see next row |
| above + Solyc05g055343 | 95.7/100 | the chr12 genes belong to the Solyc02g065670 / Solyc05g055343 lineage, excluding GAME18 |
| above + Solyc07g043500 (GAME18) | 99.9/100 | GAME18 is the sister lineage |
| Soltor1_04g028260 + its aeth/ang/mac orthologs (chr4 UGT array) | 98.7/100 | joined to Solyc11g007480 at 90.1/77 |

Round 1, without Solyc05g055343, grouped Solyc02g065670 with the chr12 genes at 98.9/100. Adding the 187-aa
Solyc05g055343 fragment lowers that node to 8.4/68. The node that excludes GAME18 stays high (95.7/100).

Outputs: `1c_tree/set.mafft.faa` (alignment), `set.mafft.trimal.faa` (trimmed), `game17_18.treefile`
(ML tree, SH-aLRT/UFBoot labels), `game17_18.contree`, `game17_18.iqtree`, `game17_18.rooted.nwk`.
Figure: `1c_tree/Fig_game17_18_gene_tree.pdf` / `.png` (183 × 247 mm, 300 dpi, Arial, tips coloured by species,
UFBoot ≥ 70 at nodes, named tomato genes in bold, the eight candidate loci marked `*`, no in-figure title).

## 1d. Synteny

Existing MCScanX runs only (`06_synteny.py`; outputs in `1d_synteny/`).

**Chr7 GAME cluster.** In every species one large block (aethiopicum 598, N = 259; anguivi 611, N = 273;
macrocarpon 579, N = 276; torvum 566, N = 323) is collinear with the cluster. Within Solyc07g043410–043500 it pairs
four genes: Solyc07g043410 (GAME2), 043420 (GAME11), 043460 (GAME6) and 043490 (GAME1)
(`cluster_collinear_pairs.tsv`). The GAME2 partner is Solaet3_07g025770, Solang8_07g023880, Solmac3_07g016090 and
Soltor1_07g014590.

**GAME17 and GAME18 positions.** In all four genomes the GAME6 partner and the GAME1 partner are adjacent
annotated genes, with no gene at the GAME17 (043480) position. The GAME1 partner is followed directly by the
Solyc07g043510 partner, with no gene at the GAME18 (043500) position (`cluster_positions.tsv`). A DIAMOND blastx of
the genomic interval from the GAME6 partner to the Solyc07g043510 partner (aethiopicum chr7:97,937,493–98,005,909;
anguivi chr7:86,230,517–86,299,128; macrocarpon chr7:87,360,105–87,407,586; torvum chr7:81,293,626–81,429,282)
against tomato GAME17 and GAME18 found only hits at 26.6 to 35.4% identity. All of them fall inside the annotated
GAME1 partner gene (`interval_blastx.tsv`). There is no unannotated GAME17 or GAME18 copy at those positions.

**Tomato region collinear with the candidate loci** (`candidate_locus_synteny.tsv`):
- Solaet3_07g008740 has no collinear partner of its own. It lies inside block 585 (aethiopicum chr7 vs tomato chr4,
  N = 166), between Solaet3_07g008730 (partner Solyc04g008310) and Solaet3_07g008760 (partner Solyc04g008300). It is a
  tandem copy at the Solyc04g008310 locus on tomato chr4, not at the chr7 GAME cluster.
- Solaet3_12g007260 is collinear with Solyc05g055343 in block 879 (aethiopicum chr12 vs tomato chr5, N = 482), between
  the partners of Solyc05g055340 and Solyc05g055350. It also pairs with Solyc11g007470 in the smaller block 905
  (chr12 vs chr11, N = 45). Solyc05g055343 is a 187-aa glycosyltransferase fragment in ITAG4.0.
- The anguivi and macrocarpon chr12 genes have the same two partners. Solmac3_12g003900 is collinear with
  Solyc05g053120. The macrocarpon and torvum GAME17 candidates lie in blocks collinear with tomato chr4. The torvum
  GAME18 candidate lies in block 780 (torvum chr4 vs tomato chr11).

## 1e. Verdict

`1e_verdict.tsv` holds the full evidence strings.

| gene | species | outcome | nearest homolog (identity) | RBH | tree placement (SH-aLRT/UFBoot) | synteny |
|---|---|---|---|---|---|---|
| GAME17 | aethiopicum | ortholog absent | Solaet3_07g008740 (64.5%) | no (Solyc04g008310) | outside the GAME17 lineage (90.3/99) | GAME17 position empty; tandem copy at the Solyc04g008310 locus |
| GAME17 | anguivi | ortholog absent | Solang8_07g008430 (64.5%) | no (Solyc04g008310) | outside the GAME17 lineage (90.3/99) | GAME17 position empty; flanks collinear with tomato chr4 |
| GAME17 | macrocarpon | ortholog absent | Solmac3_04g007640 (60.1%) | no (Solyc04g008310) | Solyc04g008310 ortholog (95/100) | GAME17 position empty; chr4 block |
| GAME17 | torvum | ortholog absent | Soltor1_04g008260 (59.1%) | no (Solyc04g008310) | Solyc04g008310 ortholog (95/100) | GAME17 position empty; chr4 block |
| GAME18 | aethiopicum | ortholog absent | Solaet3_12g007260 (60.3%) | yes vs ITAG4.0; no vs full-length Solyc02g065670 | Solyc02g065670 / 05g055343 lineage, excludes GAME18 (95.7/100) | GAME18 position empty; collinear with Solyc05g055343 |
| GAME18 | anguivi | ortholog absent | Solang8_12g006750 (57.6%) | as aethiopicum | as aethiopicum (95.7/100) | as aethiopicum |
| GAME18 | macrocarpon | ortholog absent | Solmac3_12g006910 (60.1%) | as aethiopicum | as aethiopicum (95.7/100) | as aethiopicum |
| GAME18 | torvum | ortholog absent | Soltor1_04g028260 (54.9%) | no (Solyc11g007480) | Solyc11g007480 clade (90.1/77) | GAME18 position empty; chr4 array collinear with tomato chr11 |

No species is scored "unresolved". For each locus the three lines of evidence agree once the truncated ITAG4.0
Solyc02g065670 model is accounted for. The weakest point is GAME17 in aethiopicum and anguivi. Those two genes are the
closest eggplant relatives of the GAME17 lineage, but they branch before the split of GAME17 from the tomato chr5
pair (Solyc05g053120/053400), so they are out-paralogs, not orthologs.

## 1f. Results that used the candidate loci as GAME17 or GAME18 (listed, not recomputed)

`1f_consequences.tsv`: 185 files, each with the number of lines matching GAME17 (name or any of the four GAME17
candidate IDs) and GAME18. Built by `09_consequence_inventory.py`. It excludes intermediate rebuild directories,
`*.chr8_bak` backups, sequence files, JSON and per-sample salmon quant files. Main entries by category:

- **Inventory / locus definition:** `results/tables/Table3_GAME_inventory.tsv`,
  `results/cluster_pull/game/out/game_inventory.tsv`, `game_besthit_supp.tsv`,
  `results/source_data/Fig11_game_copynumber.csv`, `results/phase1b_pangenome/copynumber_matrix.tsv`,
  `results/source_data/GAME_candidate_loci.bed`, `results/game9_locus/GAME_candidate_loci_12.bed`,
  `results/source_data/GAME_tomato_anchors.tsv`, `results/tables/Table_P1_locus_coordinates.tsv`,
  `Table_P1_locus_anchoring_audit.tsv`, `Table_P1_mcscanx_tomato_confirm.tsv`, `Table_P1_synteny_duplication.tsv`,
  `Table_PG1_outgroup_audit.tsv`, `Table_PG1_pathway_ortholog_map.tsv`, S23, and the manuscript_pass_tables copies.
- **Table 6 branch substitutions (GAME18 only):** `results/table6_branch_subs/Table_branch_substitutions.tsv`,
  `sites.tsv`, `GAME18.aln.faa`, `README.md` (polarised against Solyc02g065670 / A0A3Q7EZV4), and derived tables
  `Table_P1_macrocarpon_substitutions.tsv`, `_by_class.tsv`, `Table_P1_convergence.tsv`,
  `Table_P1_lead_enzyme_variants.tsv`, `Table_P1_structural_variant_map.tsv`, `Table_P1_structural_superposition_qc.tsv`,
  `Table_P1_optionB_old_new.tsv`, `results/source_data/leadenz/struct/substitution_{burial,colors}.tsv`.
- **Codon tests and gene trees (GAME18 only; GAME17 was not tested):** `results/game_selection/GAME18/` (GAME18_sub01
  BUSTED/RELAX/aBSREL), `results/game_selection/_pathway/GAME18/`, `perfamily_selection_summary.tsv`,
  `subtree_selection_summary.tsv`, `pathway_partitions.tsv` (pathway BUSTED/RELAX combinations), S6, S7, S16,
  `results/source_data/Fig10_selection_summary.csv`, `Table_P1_selection_by_class.tsv`,
  `results/cluster_pull/game/family/GAME18/` (IQ-TREE/RAxML-NG trees), `Table5_GAME_tree_congruence.tsv`, S3,
  `results/figures/Table_power_codon.tsv`.
- **Population contrast (both):** `Table_P1_organ_contrast*.tsv`, `Table_P1_pbs_standardized.tsv`,
  `Table_P1_partition_null*.tsv`, `Table_P1_coding_burden*_null.tsv`, `Table_P1_within_species_{coding,variants}.tsv`,
  `Table_P1_organ_qc_per_locus.tsv`, `Table_P1_organ_snpeff_perlocus.tsv`, `Table_P1_snpeff_enrichment.tsv`,
  `Table_P1up_aeth_fixed_segregating_all17.tsv`, per-SNP `results/source_data/organ_*_per_snp.tsv`,
  `results/game9_locus/*_12.tsv`, `results/game_selection/label_sensitivity_40acc/*`,
  `results/phase1b_pangenome/a5_h3_pergene_fst.tsv`, `figures_G3/PBS_locus_percentiles.tsv`, S5, S9–S12, S18–S22.
- **Expression:** `results/tables/Table_P1_gilo_tissue_expression.tsv` (and the salmon quant files and the reports
  `docs/analyses/20_gilo_rnaseq_tissue_atlas.md`, `27_rnaseq_run_inventory.md`, which carry the gene IDs).
- **Other:** protein features, promoter motifs, NLR load, Figure 1 RIdeogram/JCVI inputs.
- **Producer scripts:** 43 scripts in `scripts/` (listed in the tsv).

## Task 2. S7 subtree labels

`task2_s7/s7_members_vs_besthit.tsv` (per member), `task2_s7/s7_label_summary.tsv`. S7 was not changed.
The S7 checked is `docs/manuscript/PLOS_supporting_datasets/S7_Dataset.tsv` (the newest of three copies; the other two
are `results/supplementary/paper1/SupplementaryData_P1S7_selection_subtree.tsv` and
`docs/manuscript/upload_v2/supplementary_data/…`, which carry older BUSTED values).

Subtrees whose label does not match their members:
1. **GAME6_sub01**, "GAME6 (single-copy ortholog)": the macrocarpon member is Solmac3_04g017210 (chr4). The
   best-hit ortholog is Solmac3_07g016120, which is also the MCScanX partner of Solyc07g043460 (GAME6) in block 579.
2. **GAME7_sub01**, "GAME7 (single-copy ortholog, 3-taxon; torvum paralog removed)": the subtree on disk has four
   tips including the torvum paralog Soltor1_07g022970 (`GAME7_sub01.codon.fasta`, `.tree.nwk`). The S7 row mixes two
   runs. busted_p 0.1020 is the HyPhy 2.5.101 multi-start rerun of this 4-taxon alignment (doc 41, "GAME7_sub01
   0.297→0.1020"). relax_p 1, relax_k 1 and 3 aBSREL branches come from the 3-taxon run
   (`results/game_selection/_pathway/GAME7_rerun_tomato3taxon/`, BUSTED p = 0.2970).
3. **GAME18_sub01**, "GAME18 (single-copy ortholog)": members Solaet3_12g007260, Solang8_12g006750,
   Solmac3_12g006910 match the best-hit list, but Task 1 shows they are Solyc02g065670 orthologs, not GAME18 orthologs.

Differences from the best-hit list that do not make the label wrong:
- **GAME2_sub01**: torvum member Soltor1_07g014590 vs best hit Soltor1_10g021360. Soltor1_07g014590 is the MCScanX
  partner of Solyc07g043410 (GAME2) in block 566, so the subtree holds the syntenic ortholog. The best-hit list differs.
  Soltor1_07g014590 is short (bitscore 318 to GAME2, against 776 for the aethiopicum ortholog).
- **GAME4_sub01/02/03**: the best-hit list takes the chr8 copies, but the labels name chromosomes ("chr6 paralog",
  "chr8 paralog", "GAME4 (chr10 ortholog)") and each subtree's members are on the named chromosome. The chr10 copy is
  the syntenic GAME4 (label-audit control, `a5b_label_choice.json`). The best-hit list is not the right reference for
  GAME4.
- GAME1, GAME11, SGT2, SGT3: all members equal the best-hit orthologs.

## Task 3. Mismatch categories (S. aethiopicum label-choice audit)

`task3/mismatch_categories.tsv`, from `Table_A5c_margins.tsv` (chain C, the paper numbers). "Best hit outside any
collinear block" = `LOCAL_DISTANT == UNRESOLVED` (the best-hit copy has no MCScanX partner; `pg_a5c_margins.py`,
`localdist`). "Shares an orthogroup" = `same_orthogroup == True`.

| | n |
|---|---|
| mismatches | 509 |
| best hit outside any collinear block | 445 |
| share an orthogroup | 199 |
| both | 186 |
| outside a block only | 259 |
| same orthogroup only | 13 |
| neither | 51 |

186 + 259 + 13 + 51 = 509.

## Caveats

- Orthology is called against ITAG4.0. A tomato gene missing from ITAG4.0 cannot be represented.
  Solyc02g065670 and Solyc05g055343 are both incomplete models, so the GAME18-adjacent lineage is resolved with the
  UniProt 391-aa model as the only full-length tomato sequence.
- The node joining Solyc02g065670 to the chr12 genes is weak once Solyc05g055343 is included (8.4/68). The chr12 genes
  belong to the Solyc02g065670 + Solyc05g055343 lineage, but the tree does not resolve which of those two tomato
  models is the closer partner. Synteny points to Solyc05g055343 and identity to Solyc02g065670. Either reading
  excludes GAME18.
- The macrocarpon and torvum GAME17 candidates (Solmac3_04g007640, Soltor1_04g008260) are the Solyc04g008310
  orthologs. In the aethiopicum and anguivi tandem array, the Solyc04g008310 orthologs in the tree are
  Solaet3_07g008750 and Solang8_07g008440, while MCScanX pairs Solaet3_07g008730 with Solyc04g008310.
