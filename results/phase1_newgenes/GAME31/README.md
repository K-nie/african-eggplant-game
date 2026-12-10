# GAME31 — Phase 1 worked example (PLOS Genetics upgrade)

**What & why.** GAME31 is a fruit-detoxification 2-ODD and the gene the fruit-domestication
hypothesis rests on. This is the end-to-end template for the array genes: anchoring → per-copy
expression → outgroup audit of every member → validated codon alignment → selection → Fitch →
within-species. Run 2026-11-08.

## Inputs / tool versions
- Proteomes `data/proteomes/{aeth,ang,mac,tor}.fa`; CDS `data/genomes/*/S*_cds.fasta`; GFF3 (inline `sollyc4.0_ID`).
- Tomato ITAG4.0 proteome; references `data/pathway_refs/pathway_queries.faa` (SlGAME31 Solyc02g062460, SmGAME31).
- Pangenome TPM `data/pangenome_expression/S{aet3,ang8,mac3,tor1}_TPM_counts.csv` (SolPanGenomics, Benoit 2025).
- atlas plant (cultivar group not recorded) organ RNA-seq `results/rnaseq_gilo/quant/*/quant.sf` (salmon on aeth CDS; PRJNA523664, Song 2019).
- 9 extra *S. aethiopicum* genomes `data/extra_aethiopicum/*.genome_annotation.gz` (each a tar: `*proteins.fasta`).
- DIAMOND 2.1.10; MAFFT --auto; IQ-TREE3 (`/usr/local/bin/iqtree3`); pal2nal.pl; HyPhy 2.5.101 (miniconda `eggplant-phase1`).

## 1. Anchoring (tree + synteny, NOT best hit) — RESOLVED
- GAME31 orthologs are on **eggplant chr1** (tomato chr2 ↔ eggplant chr1 rearrangement), a **tandem array
  2/2/4/4** (aeth/ang/mac/tor). IQ-TREE3 (Q.PLANT+G4, 1000 UFBoot, `results/phase1_anchor/GAME31_tree.*`):
  the eggplant chr1 array is sister to the whole tomato chr2 GAME31+GAME31-like(062500)+062490 array
  (UFBoot 100), outgroup = tomato chr1 2-ODD34 (Solyc01g006580/006610). Cárdenas SmGAME31 groups with
  the aeth/ang 01g001010+01g001030 pair.
- **Outgroup audit (every member):** all 12 array copies in all four genomes carry
  `sollyc4.0_ID=Solyc02g062460/062500/062490` → every member is a synteny-confirmed GAME31-clade gene,
  including all four *S. torvum* copies. No misanchoring. *S. torvum* HAS GAME31 (unlike GAME7).

## 2. Per-copy expression (pangenome + atlas); main copy flagged
Pangenome max TPM per copy — **main expressed copy per genome in bold**:
- aeth: **01g001010 (79.7)**, 01g001030 (19.0)
- ang: 01g001010 (64.0), **01g001030 (94.0)**
- mac: **01g001170 (1425.7)**, 01g001250 (251.9), 01g001220 (213.1), 01g001180 (80.3)
- tor: **01g001120 (447.3)**, 01g001150 (168.4), 01g001130 (14.3), 01g001050 (0.8; near-silent)

GAME31 is **highly expressed** (mac main copy 1426 TPM). **atlas plant (cultivar group not recorded) organ RNA-seq (10 runs) = 0 TPM for both
aeth copies** — the atlas is leaf/vegetative-heavy and GAME31 is a fruit-peel 2-ODD; its fruit-biased
expression cannot be confirmed from PRJNA523664. Flag for a fruit-peel/stage RNA-seq follow-up.

## 3. Selection — NULL (main-copy orthoset: aeth 01010, ang 01030, mac 01170, tor 01120)
Validated codon alignment (`GAME31.codon.fasta`, 4 taxa, 960 nt/320 codons; all CDS mult-of-3, no internal
stop, translation==protein; pal2nal clean). HyPhy 2.5.101, test = aeth+mac:
- **BUSTED p = 0.198** (no episodic diversifying selection)
- **RELAX p = 0.101, K = 3.16** (intensification *trend* on the domesticated branches, not significant)
- **aBSREL 0/5** positive branches
Like the core enzymes — null, with only a weak RELAX-K intensification hint.

## 4. Fitch substitutions — aeth 2, mac 17 (mac CONFOUNDED by the array)
Protein Fitch, (((aeth,ang),mac),torvum): **aeth-branch = 2** (66 I>M, 310 P>S); **mac-branch = 17**.
⚠️ The 17 is NOT comparable to the single-copy families: mac's main copy (01g001170) is from the
**lineage-specific expansion** (co-ortholog, not a 1:1 ortholog of aeth 01010), so the count conflates
paralog divergence with branch-specific change. This is the central "array problem" the worked example
was meant to surface — decide before batching (e.g. restrict to the aeth↔ang 1:1 pair, or ancestral
reconstruction within the array).

## 5. Within-species (9 extra S. aethiopicum genomes) — CONSERVED
DIAMOND best-hit of Solaet3_01g001010 (321 aa) vs each accession proteome: **99.7–100 % identity,
0–1 aa mismatch** in all 9 (`GAME31.within_species.tsv`). GAME31 coding is conserved within S. aethiopicum.

## Verdict for the paper
GAME31 = synteny+tree-confirmed fruit-detox 2-ODD, a lineage-specific tandem array (2/2/4/4), highly
expressed, coding-conserved within S. aethiopicum, and under **no detectable positive/diversifying
selection** on the domesticated branches (null, weak intensification trend). The array co-orthology is the
key methodological caveat to settle before the other arrays (E8, GAME8) and Phase 2.
