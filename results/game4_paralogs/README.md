# GAME4 chr10 vs chr8 paralog — residue-level comparison

Residue-level comparison of the two GAME4-labelled copies in *Solanum aethiopicum*: the
chromosome-10 copy (syntenic to tomato chr12, fruit-expressed) and the chromosome-8 copy
(best-hit, transcriptionally silent paralog), with the matching copies in *S. anguivi* and
*S. macrocarpon*, against tomato and potato GAME4. The question: does the silent chr8 copy
show structural signs of loss (broken ORF / broken motifs / eroded active-site pocket), and
is it more similar to tomato GAME4 or to a tomato chr8 gene?

Analysis only — nothing here is written into the manuscript. Run 2026-12-03.

## Inputs and provenance

| item | source | note |
|---|---|---|
| chr10 GAME4 (aeth/ang/mac) | `data/proteomes/{aethiopicum,anguivi,macrocarpon}.fa`; CDS `data/genomes/*/[S]*_cds.fasta` | `Solaet3_10g021600.1`, `Solang8_10g021550.1`, `Solmac3_10g020950.1` |
| chr8 copy (aeth/ang/mac) | same | `Solaet3_08g005700.1`, `Solang8_08g006260.1`, `Solmac3_08g005930.1` |
| tomato GAME4 | `results/game4_identity/refs/tomato_GAME4.{faa,cds.fna}` | RefSeq `NP_001352903.1` = ITAG `Solyc12g006460.2.1` (487/487 id over overlap); 487 aa |
| potato GAME4 | `results/game4_identity/refs/potato_GAME4.faa` | RefSeq `XP_006351981.1` (already in repo) |
| tomato chr8 block | MCScanX block 659 in `docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity` (ae08↔sl08, N=75) | **contains NO cytochrome P450** (see below) |
| tomato chr8 CYP proxy | ITAG `Solyc08g007050.2.1` | nearest tomato chr8 CYP72-like P450, **outside** block 659; included as the chr8 stand-in |
| tomato GAME4 structure | AlphaFold DB `AF-A0A3Q7J325-F1` (v6, 2022-06-01) | UniProt `A0A3Q7J325` (resolved from RefSeq xref); model has no heme |
| heme donor structure | RCSB `6A15` | CYP90B1, *Arabidopsis thaliana*, X-ray 1.79 Å, bound HEM (+cholesterol); 28% id to GAME4 |
| Pfam p450 HMM | InterPro `PF00067.28` (`p450`) | fetched 2026-12-03 |

The prior GAME4-identity evidence this builds on is in `results/game4_identity/` (verdict.txt,
synteny.json): chr10 copy is tomato-chr12 syntenic and fruit-expressed (11.8× q20 depth);
chr8 copy has 0 RNA-seq reads in leaf and fruit.

## The tomato chr8 block has no P450 (key finding, affects steps 1, 3, 5)

The eggplant chr8 copy `Solaet3_08g005700` is a *transposed* GAME4 paralog: it is not itself
an MCScanX collinearity anchor, it sits inside tomato-chr8 collinear block 659 between anchors
`Solyc08g014610` and `Solyc08g015620`. Screening all 75 tomato genes of block 659 with the
Pfam p450 HMM (`hmmsearch --cut_ga`, and permissively at `-E 1`) returns **zero** P450s — only
the GAME4 positive control hits (191.6 bits). BLAST of the 75 block proteins vs tomato GAME4
returns only noise (best 25–50% over 18–36 aa). Therefore there is **no tomato chr8 block
gene** to compare against; the chr8-block-gene comparison (step 5) is not computable. The
nearest tomato chr8 P450, `Solyc08g007050` (CYP72-like, PF00067 244.6 bits), lies outside
block 659 and is used only as a flagged stand-in.

## Commands / parameters

Scripts (run with conda base python, `$HOME/miniconda3/bin/python`):

1. `scripts/game4_paralog_residues_01_sequences.py` → `game4_set.faa`, `sequences.tsv`
   - block-659 P450 screen: `hmmsearch --cut_ga` and `-E 1` of `PF00067.hmm` vs the 75 block proteins.
2. alignment: `mafft --localpair --maxiterate 1000` (L-INS-i) → `game4_set.aln.faa`
3. `..._02_integrity_align.py` / `..._03_motifs.py` → `motif_check.tsv`, `identity_matrix.tsv`
   - integrity: CDS translated (standard table 1); internal-stop count, length mod 3 (frameshift), length vs GAME4 (487).
   - identity: % identical over alignment columns where both sequences have a residue (gaps excluded pairwise).
   - motifs anchored on tomato GAME4 alignment columns (1-based numbering throughout, matching `pocket_residues.tsv`): heme = `FSMGPKSCPG` (res 428–437, **Cys435**; FxxGxRxCxG scaffold, CYP72 R→K); K-helix ExxR = `ETLR` (res 358–361); I-helix = `AGFE` (res 297–300) region (canonical (A/G)GxxT is absent in GAME4/CYP72A).
4. `..._04_pocket.py` → `pocket_residues.tsv`, `_work/GAME4_with_heme.pdb`
   - superpose 6A15 onto GAME4 model: global BLOSUM62 pairwise alignment (`Bio.Align.PairwiseAligner`, gap open −11, extend −1); `Bio.PDB.Superimposer` on matched CA (420 pairs, RMSD 3.15 Å); transfer HEM into GAME4 frame.
   - pocket = GAME4 residues with any atom ≤ **5.0 Å** of any heme atom (33 residues).
5. `..._05_counts.py` → `substitution_counts.tsv`
   - differences vs GAME4 partitioned pocket / non-pocket; `scipy.stats.fisher_exact` (two-sided + greater) on the 2×2.
6. `..._06_figure.py` → `FigS_GAME4_paralog_residues.{tiff,pdf}`
   - panel a: four blocks — heme loop / K-helix / I-helix region / pocket-only — each separated by a blank column; every column labelled with its tomato GAME4 residue number (1-based, pocket numbering); differences from GAME4 shaded.
   - panel b (`_work/panelB.pml` → `_work/panelB.png`): GAME4 model (faint cartoon), 33 pocket residues as grey lines, heme as orange sticks (+Fe), positions **137 and 434 as magenta sticks** (both eggplant copies differ from GAME4), **427 and 440 as marine-blue sticks** (chr10 copy only); no waters/ions/other ligands.
   - Arial, lowercase bold panel letters, no in-plot titles/arrows, 600 dpi, 7.0 in wide.

## Results (numbers, no interpretation)

- **Integrity (all 6 eggplant copies):** CDS length divisible by 3 (no frameshift), 0 internal stop codons (no premature stop), terminal stop present. Lengths: chr10 = 482 aa (−5 vs GAME4), chr8 = 488 aa (+1). No truncation.
- **Motifs:** heme (`FSMGPK*A*CPG`, invariant Cys + Gly/Phe scaffold) and K-helix (`ETLR`) intact in every copy. I-helix `(A/G)GxxT` is absent in tomato GAME4 itself and in all GAME4-clade copies (CYP72A non-canonical); the chr8 and chr10 copies share the same I-helix-region residues, so no copy-specific break.
- **Identity:** chr8 vs GAME4 = 68.0%; chr10 vs GAME4 = 68.6%; chr8↔chr10 = 74.1%; chr8 vs tomato chr8 CYP (`Solyc08g007050`) = 49.7%. → chr8 copy groups with GAME4, not the tomato chr8 gene. (chr8 copy best genome-wide tomato BLAST hit = `Solyc12g006460` GAME4, 67.2% id, bits 715, next = chr10 then chr8 genes.)
- **Pocket substitution counts / Fisher:**
  - chr8 vs GAME4: pocket 2/33 (6.1%), non-pocket 153/451 (33.9%); OR 0.126, two-sided p = 3.8×10⁻⁴ (pocket *depleted*, not enriched).
  - chr10 vs GAME4 (control): pocket 4/33 (12.1%), non-pocket 147/448 (32.8%); OR 0.282, two-sided p = 0.0115.
- **Shared differences:** block-659 P450 count = 0 (comparison not computable). Against the `Solyc08g007050` proxy: 48 of the chr8 copy's 155 differences from GAME4 are shared, 0 of them in the pocket.

## Decisions & caveats

- Tomato GAME4 protein = RefSeq `NP_001352903.1` (matches the repo CDS used for integrity); it equals ITAG `Solyc12g006460` (ITAG is 488 aa, one trailing residue, 487/487 identical over overlap).
- The AlphaFold model has no heme; the heme is placed by superposing a plant P450 crystal (6A15, CYP90B1) at 28% identity to GAME4. CA-RMSD 3.15 Å over 420 residues; the heme lands on the FSMGPKSCPG loop (Cys435), K-helix R138 and the I-helix region, as expected for the P450 fold, but the 5-Å pocket definition is model-based, not a GAME4 crystal.
- Figure panel letters are lowercase bold (per the global Nature-style figure rule). Note: a memory entry says uppercase A/B — confirm which you want if it matters.
- `_work/` holds all intermediates (PF00067.hmm, AlphaFold/6A15 structures, block-659 extraction, PyMOL script, combined `GAME4_with_heme.pdb`).

## Tool versions

MAFFT v7.526 · HMMER 3.4 · BLAST+ 2.17.0 · PyMOL 3.1.0 · Python 3.12.3 · Biopython 1.81 ·
scipy 1.17.1 · matplotlib 3.10.9 · numpy 2.4.6 · Pfam PF00067.28 · AlphaFold model v6 · PDB 6A15.
