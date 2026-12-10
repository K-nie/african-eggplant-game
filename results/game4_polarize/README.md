# GAME4 chr10-copy alignment: where the S. macrocarpon differences lie, their polarity, and the gene model (2026-12-08)

## Question
The Table 6 GAME4 alignment (3 taxa, 482 codons) gives background dN/dS = 2.04. That value rests on the
*S. macrocarpon* vs *S. aethiopicum*/*S. anguivi* codon differences (aeth vs mac 5 synonymous / 29 non-synonymous;
anguivi vs mac 5 / 31). Where are they, on which branch did they arise, and is the *S. macrocarpon* gene model sound?

## Inputs
- Table 6 codon alignment `results/game_selection/_pathway/GAME4/GAME4.cds.fna`: *S. aethiopicum*
  Solaet3_10g021600 (chr10 copy), *S. anguivi* Solang8_10g021550, *S. macrocarpon* Solmac3_10g020950 (identified by
  exact CDS match).
- Outgroups: tomato GAME4 Solyc12g006460.2.1 (ITAG4.0 CDS); potato GAME4 RefSeq **XM_006351919.2** (*S. tuberosum*
  DM, annotated "beta-amyrin 11-oxidase-like"), found by NCBI tblastn of tomato GAME4 against *S. tuberosum* RefSeq
  mRNAs (94% identity; next hit 51%). *S. etuberosum* Soletu1_12g005130 (local SolPanGenomics genome; 92% to tomato,
  chr12) as an independent check. The GenBank "PGA2" record (AB839753) is the C-22 hydroxylase (GAME7 class), not
  GAME4, and was not used. Outgroup amino-acid identity to *S. aethiopicum* over the 482 columns: tomato 0.683,
  potato 0.689, *S. etuberosum* 0.712.
- RNA-seq: SolPanGenomics *S. macrocarpon* libraries (BioProject PRJNA1073673, paired 101 bp), first 1,500,000 read
  pairs of SRR36193567 (Smac_leaves_3) and SRR36193570 (Smac_hypo_4), streamed from ENA. SRR36193569 was tried first
  and dropped: its mate-2 file could not be streamed completely (HTTPS and FTP both cut off).

## Methods
`scripts/game4_polarize.py`: MAFFT 7.526 `--localpair --maxiterate 1000` on all five translations, back-translation,
scoring only the 482 columns where the three ingroup sequences have residues (equal to the Table 6 columns; asserted).
Polarization by parsimony with tomato + potato: for non-synonymous differences the amino-acid state, for synonymous
the codon. Both outgroups share the aeth/anguivi state → change on the *S. macrocarpon* branch; both share the
macrocarpon state → change on the aeth + anguivi stem; outgroups share a third state, or differ → unresolved.
Exons from the GFF CDS records (longest isoform). Clustering: one-sided binomial test of exon-2 enrichment
(exon 2 = 156 of 482 codons), one-sample Kolmogorov–Smirnov of all non-synonymous positions vs uniform, and the
largest count in any 50-codon window vs 10,000 uniform permutations (seed 1).
`scripts/game4_mac_rnaseq_check.py`: spliced transcripts (genome + GFF, exons incl. UTRs) of Solmac3_10g020950 and
its seven closest *S. macrocarpon* paralogs (DIAMOND; incl. the chr8 copy Solmac3_08g005930 at 73%), minimap2 2.31
`-ax sr`, primary alignments MAPQ ≥ 20, samtools 1.24 mpileup (base quality ≥ 20); junction reads = reads with
≥10 aligned bases on each side of an exon–exon junction and no soft clip.

## Results
**Differences (`game4_differences.tsv`, one row per codon column).** Non-synonymous, *S. macrocarpon* vs either
ingroup: 31 columns; by *S. macrocarpon* exon 1: 7, 2: 17, 3: 2, 4: 1, 5: 0, 6: 2, 7: 1, 8: 1. Synonymous: 5
(exon 2: 4, exon 5: 1).

**Polarity.**

| class | *S. macrocarpon* branch | aeth + anguivi stem | aeth ≠ anguivi | unresolved |
|---|---|---|---|---|
| non-synonymous (31) | 11 | 12 | 2 | 6 (outgroups share a third state) |
| synonymous (5) | 0 | 1 | 0 | 4 (3 third state, 1 tomato ≠ potato) |

*S. etuberosum* agrees with 23 of the 24 branch calls (the exception is codon 76, A→S on the *S. macrocarpon* branch,
where *S. etuberosum* also carries S).
- *S. macrocarpon* branch (codon, aeth → mac): 76 A→S, 94 T→S, 112 Y→S, 143 P→S, 149 L→F, 171 T→M, 182 H→Y, 196 D→G,
  198 V→I, 220 L→F, 337 N→D.
- aeth + anguivi stem (codon, outgroup/mac → aeth): 19 T→I, 52 Y→L, 67 D→N, 117 L→M, 125 I→V, 152 D→V, 187 E→D,
  194 I→T, 286 I→T, 302 A→S, 388 K→R, 393 V→L; synonymous 370 (AGA→AGG).

**Clustering.** 9 of the 11 *S. macrocarpon*-branch changes fall in exon 2 (codons 94–220), against 32% of the coding
length expected (one-sided binomial p = 0.0011). The stem changes are not concentrated there (5 of 12 in exon 2,
p = 0.34). Over all 31 non-synonymous differences: KS vs uniform D = 0.318, p = 0.0028; per-exon chi-square p = 0.12;
largest 50-codon window 9 differences, permutation p = 0.11.

**Gene model, genome.** Solmac3_10g020950: 8 CDS exons, all seven introns GT…AG (141, 1,842, 620, 98, 212, 968,
241 bp), spliced CDS 1,449 nt (in frame), ATG…TAA, no internal stop; identical to the alignment sequence. Exon
lengths equal those of the *S. aethiopicum* chr10 model exon for exon. Exon 2 is the most divergent exon from
*S. aethiopicum* (nucleotide identity 0.953 vs 0.974–0.993 for the others).

**Gene model, RNA-seq.**

| library | reads on GAME4 | reads at the 36 mac-vs-aeth CDS sites: genome base / other | exon-2 sites: mean / min depth | unclipped junction reads, exon 1–2 … 7–8 |
|---|---|---|---|---|
| SRR36193567 (leaf) | 843 | 1,638 / 0 | 45 / 35 | 66, 43, 38, 52, 48, 68, 53 |
| SRR36193570 (hypocotyl) | 2,297 | 5,067 / 0 | 162 / 103 | 171, 154, 108, 120, 114, 139, 108 |

Every *S. macrocarpon* base at the differing sites is carried by every overlapping read, and every exon–exon junction,
including both junctions of exon 2, is spanned by unclipped reads. The model is sound: the exon-2 differences are in
the transcribed gene, not an annotation or assembly error.

**Reading.** dN/dS = 2.04 does not rest on one near-zero branch alone. The non-synonymous differences are split
between the *S. macrocarpon* branch (11) and the aeth + anguivi stem (12), with few synonymous changes on either
(dS near the floor of what 482 codons can measure). The *S. macrocarpon*-branch changes concentrate in exon 2.

## Relation to existing tables
`results/tables/Table_P1_macrocarpon_substitutions.tsv` (commit 1ba6042, 2026-11-14; builder not in the repo) lists
13 *S. macrocarpon*-branch substitutions for GAME4 (tomato + potato polarized). This analysis finds 11 with both
outgroups agreeing, plus 6 non-synonymous sites where *S. macrocarpon*, aeth/anguivi and the outgroups each carry a
different amino acid (a change on both branches under parsimony). The counting rule behind 13 is not recorded; the
two agree on codons 76, 220 and 337 named in that table.

## Outputs
`game4_5taxa.codon.fna`, `game4_differences.tsv`, `summary.txt`, `rnaseq_check.tsv`, `rnaseq_summary.txt`,
`potato_GAME4_XM_006351919_cds.fna`, `setu_GAME4_cds_all.fna`, `tomato_GAME4.faa`, `mac_GAME4.faa`,
`_rnaseq/ref.fa` (transcripts) and the two BAM files. Reads are not kept (streamed from ENA; re-run the script).

## Versions
MAFFT 7.526, minimap2 2.31, samtools 1.24, DIAMOND 2.2.5, Biopython 1.88, scipy 1.15.2 (`eggplant-phase1`); NCBI
BLAST web tblastn (refseq_rna, *S. tuberosum*), 2026-12-08.
