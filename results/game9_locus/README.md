# GAME9 (JRE4) as a twelfth locus

GAME9 is the AP2/ERF transcription factor that regulates steroidal glycoalkaloid and
upstream mevalonate/cholesterol genes. This folder runs it through the same code paths as
the eleven GAME/SGT loci, without touching any committed table. Run 2026-12-07; full
50-accession panel (Gilo 21, Shum 29, anguivi 4).

## 1. Identifier (primary literature)
- Cárdenas PD et al. 2016, *Nat Commun* 7:10654, doi:10.1038/ncomms10654 (PMC4756317), full
  text read: "Considering that GAME9 is located on chromosome 1 (**Solyc01g090340** and
  PGSC0003DMG400025989, in tomato and potato, respectively)…" and, in Methods, "the tomato
  GAME9 (**Solyc01g090340**) and its potato ortholog (Sotub01g029510) were used as 'baits'".
  The paper gives no version suffix.
- ITAG4.0 model in the repo: **Solyc01g090340.3.1** (S. aethiopicum GFF label
  `sollyc4.0_ID=Solyc01g090340.3`).
- Thagun C et al. 2016, *Plant Cell Physiol* 57:961–975, doi:10.1093/pcp/pcw067 (JRE4): not
  in PMC; its identifier table could not be read here, so it is NOT independently verified
  from that paper. Abdelkareem A et al. 2017, *BBRC* 489:206–210, doi:10.1016/j.bbrc.2017.05.132,
  states in its abstract that JRE4 is GAME9 ("JRE4/GAME9").

## 2. S23 row (committed, unchanged)
`Solaet3_01g025970  Solyc01g090340  CONCORDANT  block 37  partner Solyc01g090340  max_tpm 38.142  gilo_shum_fst 0.0180`.
Note: S23's F_ST (0.018) is the A5-H3 genome-wide gene-body estimate without the locus SNP QC;
the locus-pipeline value below (0.0210) uses the same QC'd, ratio-of-sums estimator as Table 5.

## 3. Results

| item | value | how |
|---|---|---|
| copy number aeth/ang/mac/tor | **1 / 1 / 1 / 1** (OG0011135, single-copy) | DIAMOND blastp of tomato GAME9 vs the four proteomes with the inventory settings (`-k 25 --evalue 1e-20 --id 30 --query-cover 50`, as `cluster/game_homology.sh`); best hits Solaet3_01g025970 (79.1 %), Solang8_01g026960 (79.1 %), Solmac3_01g025120 (74.0 %), Soltor1_01g025910 (78.3 %), all OG0011135; OG member counts from Orthogroups.tsv = 1/1/1/1 |
| synteny | **syntenic, tomato chr1** | MCScanX anchor itself (block 37, ae01&sl01, N = 1,447) paired with Solyc01g090340; ±15-gene window: 22/22 tomato-tagged neighbours on chr1 |
| SNPs (pre/post QC) | 132 / **105** | script-60 filters with the fixed 11-locus thresholds (DP ∈ [272.75, 2182] from median 1,091; ExcHet < 1e-6; MQ < 40; MQ0F > 0.10): 26 DP, 1 MQ removed |
| gene F_ST (ratio of sums) | **0.0210** (mean per-SNP 0.0314; max δ 0.2365; 0 SNPs above floor) | `scripts/game9_40_organ_contrast.py` |
| PBS_Gilo / PBS_Shum | **0.0183 / 0.0029** | same |
| background percentile Gilo / Shum | **0.329 / 0.255** → **baseline-level** | `scripts/game9_56_pbs_standardized.py` (1,002 windows, identical to the 11-locus run) |
| background empirical p | **0.8584** (Holm 1.000, BH 0.9472 over 12) | script 40 copy |
| matched-null p | **0.8364** (Holm 1.000, BH 0.9401 over 12) | `scripts/game9_53_matched_nulls.py`, seed 20260921, 10,000 draws |
| branch substitutions (Fitch, 4-taxon, torvum outgroup) | **aeth 0, mac 5** (212 scored columns; mac I3S, E71K, V74M, P178Q, G196R in alignment coordinates) | `reconstruct()` from `scripts/42_threeway_convergence.py` on the MAFFT L-INS-i alignment |
| RELAX (test = aeth + mac) | **p = 0.1943, K = 0.602** (LRT 1.685) | HyPhy 2.5.101, RELAX v4.7, tree ((aethiopicum{Test},anguivi),macrocarpon{Test},torvum) |
| BUSTED | **p = 0.2714** (LRT 1.222) | HyPhy 2.5.101, `--srv Yes`, tree ((aethiopicum,anguivi),macrocarpon,torvum) |
| Gilo organ atlas (mean TPM) | leaf 0.1, fruit 0.5, flower 0.0, root 0.0 | salmon quant.sf of PRJNA523664 runs, isoforms summed, replicate mean (method reproduces GAME11 fruit 66.9 / flower 59.2) |
| SolPanGenomics S. aethiopicum libraries | expressed in 21/21 (TPM 2.2–38.1; max 38.14 = S23 max_tpm) | `data/pangenome_expression/Saet3_TPM_counts.csv` (apex/cotyledon/hypocotyl/flower/leaf; no fruit/root) |
| coding variation, 9 extra S. aethiopicum genomes | **6/9 identical (214/214 aa, 0 differences)**; PI247828 2 aa differences + one 2-aa indel; PI441895 and PI441899 0 aa differences + one 2-aa indel (alignment 216 vs 214) | DIAMOND blastp of Solaet3 GAME9 (214 aa) vs each accession's proteome, best hit (method of `Table_P1_within_species_coding.tsv`) |

**Taxon set for the codon tests:** the four assembled genomes (aethiopicum, anguivi,
macrocarpon, torvum), one 1:1 ortholog each; no tomato in the codon alignment (same as the
families with an S. torvum ortholog).

## 4. Multiple testing with a 12th locus / 11th family
- Organ contrast (12 loci): uncorrected p of the existing 11 loci are unchanged; corrected
  values move — background test Holm SGT2 0.9103 → 0.9930, BH 0.3553 → 0.3876 (top five),
  0.5730 → 0.6251 (GAME6/7/4), 0.6471 → 0.7059 (SGT3); matched null Holm SGT2 0.9426 → 1.000,
  BH 0.3350 → 0.3655, 0.6179 → 0.6740, 0.6873 → 0.7498. GAME18/SGT1 unchanged (0.9472 / 0.9401).
- Codon tests (11 families): GAME9's RELAX p is the smallest, so BH RELAX q drops for others:
  GAME11 and SGT1 1 → 0.7902, SGT3 1 → 0.8652, GAME1 and GAME4 1 → 0.9559, rest 1. GAME9
  q = 0.7902. BUSTED q stays 0.5 for all eleven (GAME9 0.5).

## 5. Rows
Table 5 (column order of `Table5_organ_contrast.tsv`):
`GAME9  transcription_factor(AP2/ERF)  Solaet3_01g025970  chr1  93689865  93695595  105  132  105  0.0210  0.0314  0.2365  0  0.0183  0.0029  0.8584  1.0000  0.9472`
(Holm/BH computed over 12 loci.)

Table 6 (column order of `Table6_branch_substitutions.tsv`):
`GAME9  transcription_factor(AP2/ERF)  212  1  0  5  0  0  0`

## Commands
```
python scripts/game9_60_qc.py                      # GAME9 QC with fixed 11-locus thresholds
python scripts/game9_40_organ_contrast.py          # 12-locus contrast + background (paths only changed)
python scripts/game9_56_pbs_standardized.py        # PBS baseline percentiles / calls
python scripts/game9_53_matched_nulls.py           # matched nulls, seed 20260921
mafft --localpair --maxiterate 1000 --anysymbol selection/GAME9.pep.faa > selection/GAME9.pep.aln.faa
pal2nal.pl selection/GAME9.pep.aln.faa selection/GAME9.cds.fna -output fasta > selection/GAME9.codon.fasta
hyphy relax  --alignment GAME9.codon.fasta --tree GAME9.relax.nwk --test Test
hyphy busted --alignment GAME9.codon.fasta --tree GAME9.tree.nwk --srv Yes
```
Interpreter: conda base Python 3.12.3. Tools: bcftools (eggplant-phase1 env), DIAMOND
(miniconda3/bin), MAFFT 7.526 / pal2nal / HyPhy 2.5.101 (eggplant-phase1 env).

## Caveats
- The family HyPhy runs were done on the cluster (`selection_env`; RELAX v4.7 / BUSTED v3.1
  analysis versions in their JSONs); GAME9 was run locally with HyPhy 2.5.101. Same analysis
  options; the binary build differs.
- GAME9's QC used the 11-locus DP thresholds rather than recomputing the pooled median with
  GAME9 included, so the eleven existing loci keep exactly their published SNP sets.
- The branch-substitution positions are alignment columns, not residue numbers of a reference.
- GAME9 is a transcription factor, not an enzyme; its "enzyme_class" entry is a label choice.
- Within-species `gaps` column = DIAMOND gap openings (outfmt `gapopen`); the original
  `Table_P1_within_species_coding.tsv` producer is not in the repo, so whether its `gaps` counted
  openings or gap positions could not be checked. Indels were not inspected for frameshift/annotation artefacts.

## Release 3.0.0: GAME17 and GAME18 loci removed

GAME17 and GAME18 have no ortholog in the four genomes (`results/game17_18_orthology/`). Their loci were dropped from the tables of this folder after the run: the rows of `GAME_candidate_loci_12.bed`, `organ_contrast_per_snp_12.tsv`, `Table_matchednull_12.tsv`, `Table_organ_contrast_12.tsv` and `Table_pbs_standardized_12.tsv`, and the positions inside their gene windows (gene ± 2 kb) in `organ_qc_fail_positions_12.tsv`. The remaining values were not recomputed. The GAME9 values (Supplemental Table S33) are per-locus and do not depend on the other loci. The Holm and BH columns were computed over the original twelve loci. The run logs (`run40.log`, `run53.log`, `run56.log`) are the unedited output of the run.
