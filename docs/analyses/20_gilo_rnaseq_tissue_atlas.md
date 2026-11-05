# GAME/SGT pathway expression across Gilo organs (tissue atlas)

**Status: complete (2026-09-22; GAME4 gene-ID corrected 2026-10-09).** A reviewer-driven follow-up asking whether any
public transcriptome can corroborate the paper's regulatory-divergence reading of the
GAME/SGT organ contrast. It cannot test that reading directly (see the scope caveat
below); this analysis delivers the honest, weaker thing the available data support — a
within-genotype record of *where in the Gilo plant the pathway is transcribed*.

## Question

The organ contrast (README 15/16, Fig 11) partitions Gilo (fruit crop) against Shum (leaf
crop) at the DNA level and reads the split as regulatory rather than coding. A direct
expression test of that claim needs matched fruit-crop-vs-leaf-crop transcriptomes. **No
such data exist** (see "Scope and what this does *not* show"). What is available under the
paper's own reseq BioProject (PRJNA523664) is a 10-run RNA-seq tissue atlas of a **single
Gilo genotype**: leaf ×5, fruit ×2, flower ×2, root ×1. The answerable question is
therefore descriptive: are the ten pathway genes transcribed in Gilo, and how does their
expression distribute across organs?

## Data

- **Reads.** PRJNA523664 (Song et al. 2019), the 10 runs whose `library_name` matches
  `RNA_Gilo_*`. All *Solanum aethiopicum*, Illumina, paired-end. Total ~2.3 GB, ~1.1–2.2 M
  read pairs per run (shallow). Run→tissue map in
  `data/transcriptomes/gilo_rnaseq/manifest.tsv`.
  - leaf: SRR8640119, SRR8640108, SRR8640116, SRR8640117, SRR8640169 (n=5)
  - fruit: SRR8640171, SRR8640172 (n=2)
  - flower: SRR8640173, SRR8640174 (n=2)
  - root: SRR8640170 (n=1)
- **Reference.** `data/genomes/aethiopicum/Saethiopicum_cds.fasta` (38,872 CDS
  transcripts, the same *S. aethiopicum* Y11/Solaet3 annotation used throughout Paper 1).
- **Pathway genes.** Primary aethiopicum single-copy ortholog per family (the copy carried
  through the phylogenetics/selection analyses): GAME1 Solaet3_07g025830, GAME2
  Solaet3_07g025770, **GAME4 Solaet3_08g005700 (CYP88B1, chr8)**, GAME6 Solaet3_07g025820, GAME7
  Solaet3_07g036450, GAME11 Solaet3_07g025790, GAME18 Solaet3_12g007260, SGT1
  Solaet3_06g003140 (a copy of the chr6 tandem array), SGT2 Solaet3_09g014820, SGT3
  Solaet3_11g011340. All confirmed present in the reference CDS. (GAME4 corrected
  2026-10-09 — see the correction note under Result; it had previously been keyed to the
  chr6 model Solaet3_06g020090, which is **not** the GAME4 ortholog used anywhere else in
  Paper 1.)

## Method

- **Quantification.** salmon 2.7.0 selective-alignment. Index built on the reference CDS
  (`salmon index -k 31`); per-sample `salmon quant -l A --validateMappings`. TPM summed to
  the gene level across isoforms (all `mRNA:<gene>.*` transcripts). Replicate TPM averaged
  within a tissue.
- **Why salmon on CDS, not a genome aligner.** The runs are shallow and the target is ten
  named genes, not novel-transcript discovery; transcript-level pseudo-quantification
  against the annotated CDS is the right tool and avoids a heavy genome-alignment pass.

## Scope and what this does *not* show (read before citing)

- **This is a within-Gilo tissue atlas, not a crop contrast.** Every run is one genotype,
  the fruit crop (Gilo). There is **no Shum and no wild transcriptome** in PRJNA523664, and
  a targeted ENA search returns zero Shum-labelled RNA-seq for *S. aethiopicum* anywhere.
  So this cannot show that the fruit-vs-leaf DNA partition corresponds to an expression
  difference between the crops — the paper's actual regulatory claim. It shows only that
  the pathway is transcribed, and in which Gilo organs.
- **Replication is thin and unbalanced** (leaf 5, fruit 2, flower 2, root 1). No formal
  differential-expression test is run; tissue means are descriptive. A leaf-vs-fruit
  contrast *within Gilo* would be underpowered and is not attempted.
- The one dataset that could speak to cross-lineage pathway expression (PRJNA1073673,
  Benoit et al. 2025 — the paper's ref 1) is a single Gilo accession, not a crop contrast:
  the deposited ENA metadata is 21 leaf RNA-seq runs of PI 424860 (Gilo), with *S. aethiopicum*
  not split into Gilo vs Shum (verified 2026-10-13, README 24). It was deliberately **not** used,
  because a single leaf-only Gilo accession cannot supply the fruit-vs-leaf, Gilo-vs-Shum contrast
  and would overlap with the cited work. The decisive missing experiment — a matched Gilo-vs-Shum
  organ transcriptome — is stated as a limitation in the manuscript (Discussion), and an exhaustive
  public-archive sweep (README 24) confirms no such dataset exists.

## Result

Nine of the ten pathway genes are transcribed in Gilo (GAME4 at the chr8 ortholog is
undetected — see below), and the pathway's expression is
fruit- and flower-biased: high in fruit and flower, low in leaf, near-zero in root.
Mean gene-level TPM per organ (isoforms summed; replicate TPM averaged within tissue):

| Family | aeth gene | leaf (n=5) | fruit (n=2) | flower (n=2) | root (n=1) |
|---|---|---:|---:|---:|---:|
| GAME1 | Solaet3_07g025830 | 0.04 | 0.73 | 0.00 | 0.00 |
| GAME2 | Solaet3_07g025770 | 0.31 | 6.41 | 5.00 | 0.00 |
| **GAME4** | Solaet3_08g005700 | 0.00 | 0.00 | 0.00 | 0.00 |
| GAME6 | Solaet3_07g025820 | 0.67 | 9.09 | 12.89 | 0.00 |
| GAME7 | Solaet3_07g036450 | 0.72 | 11.84 | 10.73 | 0.84 |
| GAME11 | Solaet3_07g025790 | 4.52 | 66.86 | 59.25 | 0.67 |
| GAME18 | Solaet3_12g007260 | 0.00 | 1.94 | 0.69 | 0.47 |
| SGT1 | Solaet3_06g003140 | 0.05 | 2.56 | 5.18 | 1.31 |
| **SGT2** | Solaet3_09g014820 | 0.47 | 6.92 | 1.01 | 0.00 |
| SGT3 | Solaet3_11g011340 | 0.00 | 3.10 | 2.33 | 0.00 |

- **GAME11 dominates** the pathway signal (fruit 66.9, flower 59.3 TPM), an order of
  magnitude above the next family; the whole pathway peaks in fruit and flower.
- **SGT2**, one of the two lead organ-contrast loci, is fruit-loaded (6.9 fruit vs 0.5
  leaf) — consistent in direction with a fruit-crop pathway, though this is a
  within-Gilo observation and not the crop contrast (see scope caveat).
- **GAME4 (CYP88B1, Solaet3_08g005700)**, the other lead organ-contrast locus, is
  transcriptionally undetected across every sampled organ (0.00 TPM in all 10 runs; no
  read pairs assigned to its CDS). In this shallow CDS-only atlas its transcript is below
  the detection floor, so the atlas neither supports nor refutes an expression role for
  GAME4 — it simply cannot resolve it here.

**Correction (2026-10-09).** GAME4 was previously quantified against `Solaet3_06g020090`
(chr6), which is **not** the GAME4 ortholog used anywhere else in Paper 1. The canonical
GAME4 — synteny-confirmed CYP88B1 on chr8, `Solaet3_08g005700` (anchor table
`GAME_tomato_anchors.tsv`, candidate-loci BED, organ contrast, convergence, ddG) — now
keys this atlas. Re-aggregating the existing per-run `quant.sf` against `Solaet3_08g005700`
gives 0.00 TPM in every organ (vs the old gene's ≤ 0.17). The manuscript claim "GAME4 sits
at the detection floor in every organ" holds and is now backed by the correct gene. Only
the GAME4 row changed; all other families are unaffected. The chr8 and chr6 GAME4 figure
cells are both at/near the floor, so the heatmap conclusion is unchanged.

**Mapping-rate caveat.** salmon selective-alignment mapped 20.9–55.1 % of read pairs
(median ~29 %; per-run: leaf 26.5–55.1, fruit 25.5/31.0, flower 27.1/30.8, root 20.9).
These rates are modest because the reference is **CDS-only** — reads from UTRs,
retained introns/pre-mRNA, and rRNA have no target and go unmapped — not because of a
reference/sample mismatch. The rates are adequate for the descriptive
presence/absence and coarse organ-ranking this atlas reports, but not for a
quantitative differential-expression contrast (which the scope caveat already
excludes, there being no Shum comparator and thin, unbalanced replication).

Figure `Fig_P1_gilo_tissue_expression.{pdf,png}` renders these means as a families ×
organs heatmap (log colour), with GAME4 and SGT2 bold on the axis.

## Reproduce

```bash
# reads (2.3 GB) -> data/transcriptomes/gilo_rnaseq/ ; see manifest.tsv for the FTP list
conda activate eggplant-rna   # salmon 2.7.0
cd analysis
salmon index -t data/genomes/aethiopicum/Saethiopicum_cds.fasta \
  -i results/rnaseq_gilo/salmon_index -k 31 -p 4
python scripts/55_gilo_rnaseq_tissue_atlas.py   # quant + aggregate + figure
```

## Outputs

- `results/tables/Table_P1_gilo_tissue_expression.tsv` — per-family per-sample TPM plus
  per-tissue means; header carries the scope caveat and replicate counts.
- `results/figures/Fig_P1_gilo_tissue_expression.{pdf,png}` — families × tissues mean-TPM
  heatmap (log colour), GAME4 and SGT2 (the two lead organ-contrast loci) bold on the axis.
- `results/rnaseq_gilo/salmon_index/`, `results/rnaseq_gilo/quant/<run>/` — index and
  per-sample salmon output (quant.sf, logs, mapping rate).

## Tool versions (pinned)

salmon 2.7.0 (bioconda, env `eggplant-rna`); Python 3.x with pandas, numpy, matplotlib
3.4.3. Reference annotation: Solaet3 / *S. aethiopicum* Y11 CDS (README 05 / data
provenance P1S4).
