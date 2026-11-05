# GAME4 identity resolution — which *S. aethiopicum* copy is the real GAME4 (reviewer item 1)

**Status: complete (2026-11-02).** Reviewer-driven follow-up to the Gilo tissue
atlas (README [20](20_gilo_rnaseq_tissue_atlas.md)). The atlas reported the
annotated *S. aethiopicum* GAME4 anchor **Solaet3_08g005700** at **0 TPM in every
tissue**, which the manuscript read as "GAME4 undetected" and folded into the
convergence argument. A reviewer asked whether that zero means GAME4 is silent, or
whether GAME4 was simply **anchored to the wrong gene model** — because salmon's EM
can zero a transcript whose reads map better to a paralog, and the genome annotation
tags *two* orthogroup members (the chr8 anchor **and** the chr10 copy
**Solaet3_10g021600**) with the *same* tomato ID `Solyc12g006460.2`.

## Question

Is **Solaet3_08g005700** (chr8, 0 TPM) the true 1:1 ortholog of tomato GAME4
(Solyc12g006460.2, tomato chr12), or is the functional GAME4 a different copy in the
same orthogroup (OG0000319)? Three independent axes decide it: **phylogeny** (which
copy shares ancestry with tomato/potato GAME4), **synteny** (tomato GAME4 sits on
chr12 — which *S. aethiopicum* copy lies in the chr12-syntenic block), and
**expression at the genome level** (which copy the RNA-seq reads actually come from,
read independently of the salmon transcriptome index).

## Method

All three pillars run from one driver, `scripts/59_game4_identity.py`, locally (no
cluster). The five OG0000319 *S. aethiopicum* members and their anguivi / macrocarpon
/ torvum orthogroup counterparts were taken from
`data/orthofinder_out/Results_Aug19/Orthogroups/Orthogroups.tsv` (OG0000319, 15
eggplant-clade members total).

- **P2 — protein phylogeny.** The 15 eggplant-clade OG0000319 proteins plus **tomato
  GAME4 NP_001352903.1** and **potato GAME4 XP_006351981.1** (fetched from NCBI by
  efetch; potato annotated "beta-amyrin 11-oxidase-like", the CYP88B1/GAME4 enzymatic
  descriptor) were aligned with **MAFFT `--auto`** and a maximum-likelihood tree built
  with **IQ-TREE** (`-m MFP` → best model **Q.PLANT+G4** by BIC; 1000 ultrafast
  bootstrap replicates). The tree is read for which *S. aethiopicum* copy is sister to
  the tomato/potato GAME4 clade.
- **P3 — synteny.** Tomato GAME4 is on tomato chr12. For a ±15-gene window flanking
  each candidate locus, the dominant tomato (`sollyc4.0_ID`) and eggplant-*melongena*
  (`solmel4.1_ID`) chromosome of the window genes was tabulated from
  `Saethiopicum_genes.gff3`. The GAME4 ortholog should sit in a tomato-chr12 /
  *melongena*-chr12 block; a single isolated best-hit tag on a locus whose whole
  neighbourhood maps elsewhere is a transposed-paralog signature, not synteny.
- **P1 — genome-mapped coverage (HISAT2 substitute).** HISAT2 is not installed on this
  machine; **minimap2 `-ax sr`** (short-read preset) was substituted to map one
  high-mapping leaf library (SRR8640119) and the fruit library where the chr10 copy
  fires (SRR8640171) to the *S. aethiopicum* genome, then **samtools** counted reads
  and mean depth over each locus, split at **MAPQ ≥ 20** (uniquely mapped) vs all, to
  rule out paralog-spillover. This reads expression from the genome, independent of the
  salmon transcriptome index that produced the original zero.

Both candidate CDS were also translated to confirm intact ORFs (neither is a
pseudogene): **Solaet3_08g005700** = 489 aa and **Solaet3_10g021600** = 483 aa, each
starting with M, ending in a stop, with zero internal stops.

## Result

All three axes converge on the **same** answer.

| axis | Solaet3_08g005700 (chr8 anchor) | Solaet3_10g021600 (chr10) |
|---|---|---|
| phylogeny | in GAME4 superclade (holds the only torvum copy) | in GAME4 superclade; co-ortholog |
| synteny (tomato GAME4 = chr12) | window = tomato **chr8** (13/21), *melongena* **chr8** (24/26) — **not** chr12 | window = tomato **chr12** (23/25), *melongena* **chr12** (21/29) — **syntenic** |
| genome reads, leaf (SRR8640119) | 0 | 0 |
| genome reads, fruit (SRR8640171) | **0** | **798 total / 713 at MAPQ ≥ 20, ~12× depth** |
| salmon (fruit SRR8640171) | 0 reads / 0 TPM | 280 reads / 105.7 TPM |
| ORF | intact (489 aa) | intact (483 aa) |

- **Phylogeny.** Tomato + potato GAME4 form a clade (UFBoot 100) that is sister to a
  eggplant-clade GAME4 superclade containing **both** the chr8-anchor lineage
  (aeth + anguivi + macrocarpon + the single torvum copy; UFBoot 100/99/100) **and**
  the chr10 lineage (aeth + anguivi + macrocarpon, no torvum copy; UFBoot 100). The
  chr8 and chr10 copies are therefore **co-orthologs** of tomato GAME4, products of a
  duplication **within** the eggplant-clade/*Solanum* lineage after the split from the
  tomato/potato lineage. (The chr8↔chr10 branching order within the superclade is the
  one weakly supported node, UFBoot 59 — immaterial here, because synteny and
  expression break the tie.) The chr8-81 Mb pair (021040/021050) and the chr6 copies
  are deep P450 paralogs on long branches, not GAME4.
- **Synteny.** The chr8 anchor lies in a solid tomato-chr8 / *melongena*-chr8 block;
  its lone `sollyc4.0_ID=Solyc12g006460.2` tag is an isolated best-hit contradicted by
  its entire neighbourhood — a **transposed/duplicated** copy. The chr10 copy lies in a
  tomato-chr12 / *melongena*-chr12 block — the **conserved ancestral GAME4 position**.
- **Expression.** Genome-mapped reads, counted independently of salmon and filtered to
  uniquely mapped (MAPQ ≥ 20), land on the **chr10** copy in fruit (713 unique reads,
  ~12× depth) and **nowhere** on the chr8 anchor in either tissue. The original 0 TPM
  at the chr8 anchor is a **true genomic zero**, not a salmon-EM artifact — and the
  functional GAME4 **is** expressed, at the chr10 locus.

**Verdict — hypothesis (b).** The functional, syntenically-positioned GAME4 in
*S. aethiopicum* is **Solaet3_10g021600 (chr10)**, which is expressed in fruit
(~53 TPM atlas mean; 105.7 TPM / ~12× in SRR8640171). The currently-annotated anchor
**Solaet3_08g005700 (chr8)** is a **silent, transposed paralog** carrying a
misleading single tomato best-hit tag. "GAME4 undetected / 0 TPM" is an **annotation
artifact of anchoring GAME4 to the wrong copy**, not a biological loss of GAME4
expression.

## Follow-up checks (2026-11-02)

Three checks demanded before re-running any downstream analysis on the new anchor.

**(1) Phylogeny detail and support.** The GAME4 ortholog clade {chr8-lineage +
chr10-lineage + tomato + potato GAME4} is strongly monophyletic (UFBoot 100),
cleanly separated from the deep chr8-81 Mb and chr6 P450 paralogs. Within it, the
chr8 lineage (aeth 08g005700 + anguivi + macrocarpon + the single torvum copy) is
well supported (UFBoot 100/99/100) and the chr10 lineage (aeth 10g021600 + anguivi +
macrocarpon) is well supported (UFBoot 100). The one weak node is the branch uniting
the chr8 and chr10 lineages as sisters: **UFBoot 59**.

**(2) Terminology — co-ortholog vs outparalog is unresolved; use "transposed
paralog".** Because that node is weak, an AU topology test (10,000 RELL replicates,
Q.PLANT+G4) compared the ML topology (chr8+chr10 sisters → chr8 is a post-tomato
*in*-paralog, i.e. co-ortholog) against a constrained topology (chr10+tomato+potato
monophyletic, chr8 outside → chr8 is a pre-tomato *out*-paralog):

| topology | logL | ΔL | p-AU |
|---|---|---|---|
| chr8+chr10 sisters (co-ortholog) | −5266.45 | 0 | 0.578 |
| chr8 outside, chr10+tomato (outparalog) | −5268.11 | 1.66 | 0.422 |

Both topologies fall in the 95 % confidence set; **neither is rejected** (ΔL = 1.66).
The gene tree therefore cannot date the chr8/chr10 duplication relative to the tomato
split, so "co-ortholog" is not supported and is avoided. The synteny-grounded,
timing-agnostic description is used instead: the chr8 copy is a **transposed paralog**
(it sits in a non-syntenic tomato-chr8 block), and the chr10 copy occupies the
ancestral, tomato-chr12-syntenic GAME4 position. Fig. S11 (a conserved chr8 copy in
all four genomes) shows only that the chr8 lineage predates the eggplant-clade MRCA —
not that it predates the tomato split.

**(3) Torvum lacks the chr10-type (functional) GAME4 — the family drops to three
ingroup taxa.** tblastn of the chr10 GAME4 protein against the whole *S. torvum*
genome returns no high-identity ortholog: the best full-length hit is torvum chr12
(~88.2 Mb) at only **34.6 % identity** (bitscore 225) and a partial torvum chr8 hit at
66.7 %. By contrast the chr8 anchor protein hits torvum chr8 at **90.5 % identity**
(bitscore 299) — a clear 1:1 ortholog. So torvum carries a strong **chr8-type** copy
but no true **chr10-type** copy; its lone OG0000319 member (Soltor1_08g005850, torvum
chr8) belongs to the chr8 lineage. Redefining GAME4 as the chr10 copy therefore makes
GAME4 a **three-ingroup-taxon family (aeth, anguivi, macrocarpon), like GAME18** —
torvum has no orthologous outgroup copy. This directly affects (a) polarisation of
*S. macrocarpon* branch substitutions (needs a torvum outgroup), (b) the four-taxon
codon scans, and (c) GAME4's weighting in the rate-aware null — all must be re-cast
as three-taxon for the chr10 GAME4, or explicitly use the chr8-lineage torvum copy as
a (paralogous) outgroup proxy with that caveat stated.

**Per-tissue expression of the chr10 GAME4 (salmon, all 10 libraries).** The signal is
**fruit-restricted**, and essentially one library carries it:

| tissue | libraries | GAME4 (chr10) TPM | NumReads |
|---|---|---|---|
| leaf | SRR8640108/116/117/119(/169) | 0 in every library | 0 |
| flower | SRR8640173, SRR8640174 | 0, 0 | 0 |
| root | SRR8640170 | 0 | 0 |
| fruit | SRR8640171; SRR8640172 | **105.7**; 0.56 | 280; 1 |

So GAME4 is **off in leaf, flower and root**, strongly on in fruit_1 (105.7 TPM) and
barely detected in fruit_2 (0.56 TPM). Caveat: the atlas-wide mapping rates are low
(20–55 %) and the fruit signal rests mainly on SRR8640171; the organ-expression claim
should be stated as fruit-biased on limited fruit replication, not as a quantitative
fruit:leaf ratio.

## Bearing on the manuscript

This overturns a claim the reviewer flagged and must propagate:

- **§3.10 heading "with GAME4 undetected"** — reframe: GAME4 (the chr10 copy
  Solaet3_10g021600) **is** detected and fruit-expressed; the 0 TPM belonged to a
  mis-annotated transposed paralog.
- **Convergence claims in the Abstract, Introduction, §3.8 and Conclusions** that
  leaned on GAME4 being undetected/silent must be re-examined and softened/reframed.
- **§3.5–3.8 and Figs 7, 9, 10** are anchored on Solaet3_08g005700. If GAME4 identity
  drives those analyses (organ F_ST, coding burden, selection scan, cophylo), they need
  re-running for **Solaet3_10g021600**, and the figures regenerated. This is the
  "if a different copy turns out to be GAME4, §3.5–3.8 and Figs 7, 9, 10 need rerunning"
  branch of the reviewer's item — it is now triggered.
- **Fig. S11** can become the synteny panel the reviewer anticipated (chr10 copy in the
  tomato-chr12 block vs chr8 anchor in the chr8 block).

Manuscript prose changes await Benjamin's decision; this README records the result the
rewrite rests on.

## Reproduce

```bash
cd analysis
python scripts/59_game4_identity.py        # all three pillars; writes results/game4_identity/
```

## Outputs

- `results/game4_identity/og0000319.{faa,aln.faa,treefile,iqtree}` — proteins,
  alignment, ML tree (Q.PLANT+G4, 1000 UFBoot).
- `results/game4_identity/synteny.json` — per-locus self-tag and ±15-gene window
  dominant tomato/*melongena* chromosome.
- `results/game4_identity/coverage.json` + `*.sorted.bam` — minimap2 genome coverage,
  reads and mean depth per locus split by MAPQ.
- `results/game4_identity/verdict.txt`, `run.log` — synthesis and full command log.
- `results/game4_identity/refs/{tomato,potato}_GAME4.faa` — NCBI reference proteins.

## Caveats

- **HISAT2 → minimap2 substitution.** HISAT2 is not installed locally; minimap2 `-ax sr`
  is a short-read genomic aligner, not splice-aware, so it maps exonic reads and
  soft-clips across introns. It is used here as a **presence / MAPQ cross-check** on
  which copy the reads come from, not as a quantification — and it agrees with salmon
  (chr10 expressed, chr8 silent) by both read counts and the direction of the result.
  A splice-aware re-run (HISAT2/STAR) would refine depth but cannot change which locus
  carries the reads.
- **Paralogy, not clean 1:1 orthology; duplication timing unresolved.** The chr8 and
  chr10 copies arise from a eggplant-clade/*Solanum* GAME4 duplication; "the GAME4
  ortholog" is resolved by synteny + expression (chr10), not by a clean 1:1 tree
  relationship, which does not exist here. The AU test (above) does not reject either
  the in-paralog or out-paralog arrangement, so the chr8 copy is described as a
  transposed paralog without asserting whether its duplication pre- or post-dates the
  tomato split.
- **torvum lacks the chr10-type GAME4 (3-taxon family).** torvum contributes a single
  OG0000319 copy on torvum chr8 that groups with the chr8 lineage (90.5 % identity to
  the aeth chr8 anchor); tblastn finds no high-identity chr10-type copy anywhere in the
  torvum genome (best full-length hit chr12 at 34.6 %). The functional (chr10) GAME4 is
  therefore present in aeth/anguivi/macrocarpon only. This **does** affect downstream
  four-taxon analyses (polarisation, codon scans, rate-aware null), which must be
  re-cast as three-taxon or use the paralogous torvum chr8 copy as an outgroup proxy
  with the caveat stated — see Follow-up check (3).
- Tomato/potato GAME4 are single reference proteins; the tree is a gene-family tree on
  one orthogroup, adequate to place the copies but not a genome-wide ortholog inference.

## Tool versions (pinned)

minimap2 2.28-r1209; samtools 1.23.1; MAFFT v7.526 (2024/Apr/26); IQ-TREE 3.0.1
(model Q.PLANT+G4, 1000 UFBoot); Python 3.14.x. Reference proteins: NCBI
NP_001352903.1 (tomato GAME4), XP_006351981.1 (potato GAME4), fetched 2026-11-02.
Genome/annotation: *S. aethiopicum* `Saethiopicum.fasta` / `Saethiopicum_genes.gff3`
(same build as README 05 / orthology unit). RNA-seq: Gilo SRA SRR8640119 (leaf),
SRR8640171 (fruit).

## §3.7 reduced — macrocarpon coding load on the chr10 ortholog (2026-11-03)

`scripts/64_game4_macsubs_outgroup.py`. On the true chr10 GAME4, Fitch reconstruction on
(((aeth,anguivi),macrocarpon),(tomato,potato)) — tomato NP_001352903.1 + potato
XP_006351981.1 as the outgroup, since S. torvum has no chr10-type copy — gives **13
macrocarpon-branch substitutions** (old chr8/torvum count 14; robust to re-anchoring) and
**0 aethiopicum-branch substitutions** (coding conserved in the focal domesticate). The
macrocarpon coding load is therefore real and on the correct gene; what the re-anchoring
removed is the *selection* signal (BUSTED/RELAX/aBSREL all null on chr10), not the load.
Per-family descriptive counts: `Table_P1_macrocarpon_substitutions.tsv` (GAME4 13 tops the
pathway; others 0–6, torvum-polarised, unchanged). **Dropped per plan:** ThermoMPNN/structural
ΔΔG (wrong protein, not tracking severity) and the length/rate-aware concentration nulls (13
still tops but no new concentration to test); counts are reported descriptively only.
