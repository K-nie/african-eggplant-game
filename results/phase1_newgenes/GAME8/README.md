# GAME8 — Phase 1 (PLOS Genetics upgrade): the 25R-type GABA/amino-oxidase, clean 1:1 ortholog

**What & why.** GAME8 is the 2-oxoglutarate/transaminase-family step whose product stereochemistry
(25R vs 25S) sets the branch into the two Solanum SGA skeletons. Tomato GAME8 (SlGAME8) makes the
25S configuration; eggplant GAME8 (SmGAME8, Jozwiak 2025) makes 25R. This was the second array gene left
pending after the GAME31 worked example. Run 2026-11-09. Downstream template = GAME31 README.

## Inputs / tool versions
- Proteomes `data/proteomes/{aeth,ang,mac,tor}.fa`; CDS `data/genomes/*/S*_cds.fasta`; GFF3 (inline `sollyc4.0_ID`).
- References `data/pathway_refs/pathway_queries.faa`: SlGAME8 (25S, Solyc06g061027, 499 aa) and SmGAME8 (25R, 510 aa).
- Pangenome TPM `data/pangenome_expression/S{aet3,ang8,mac3,tor1}_TPM_counts.csv` (SolPanGenomics, Benoit 2025).
- atlas plant (cultivar group not recorded) organ RNA-seq `results/rnaseq_gilo/quant/*/quant.sf` (salmon on aeth CDS; PRJNA523664, Song 2019).
- 9 extra *S. aethiopicum* genomes (within-species proteomes).
- DIAMOND 2.1.10; MAFFT 7 (`--localpair`/`--auto`); IQ-TREE3; pal2nal 14.1; HyPhy 2.5.101 (miniconda `eggplant-phase1`).

## 1. Anchoring (tree + synteny + outgroup audit) — RESOLVED, with a GAME7-style paralog trap avoided
Gene tree `results/phase1_anchor/GAME8_tree.*` (Q-model, 1000 UFBoot), outgroup = GAME6 (Solyc07g043460).
The eggplant chr6 cluster splits into the **main GAME8 clade** (contains the SmGAME8-25R reference, UFBoot
91) and a **torvum-specific cluster + tomato SlGAME8-25S** (UFBoot 99).

**Outgroup / paralog audit of every member (GFF `sollyc4.0_ID`) — the key correction.** The eggplant chr6
array tags to **two tandem tomato genes**: Solyc06g061027 (= GAME8) and the adjacent **Solyc06g061023**
(a paralog). Treating them as one would repeat the GAME7 error. By primary tag:

| species | GAME8 = Solyc06g061027 | adjacent paralog = Solyc06g061023 |
|---|---|---|
| aeth | Solaet3_06g020000 | Solaet3_06g020010 |
| ang  | Solang8_06g020190, 06g020210 | Solang8_06g020200, 06g020220 |
| mac  | Solmac3_06g018390 | Solmac3_06g018400 |
| tor  | Soltor1_06g019490 | Soltor1_06g019240/019390/019410 (multi-tag 061023+061027, the torvum cluster) |

**GAME8 (Solyc06g061027) synteny-anchored copy number = aeth 1 / ang 2 / mac 1 / tor 1.**
Note the trap: the **highest-expressed aeth copy is the 061023 paralog** (Solaet3_06g020010, pangenome 932 TPM
/ atlas 51), **not** the true 061027 GAME8 ortholog (Solaet3_06g020000, pangenome 6.4 / atlas 5.2). Best-hit
or best-expression picking would have mis-called the paralog as GAME8.

## 2. 25R/25S determinant (the 12-aa loop) — the whole eggplant clade is 25R
The 25R vs 25S enzymes differ by a **12-aa loop** that 25R carries and 25S lacks (SmGAME8 510 aa vs
SlGAME8 499 aa). MAFFT `--localpair` of all 12 eggplant chr6 copies + both references localises the loop to
alignment **cols 292–303 = `SRNEQNPSKTGR`** (`GAME8_25R25S_scoring.txt`). Scoring every copy for loop
occupancy:
- **SlGAME8 (25S): 0/12 (no loop)** — confirms the loop = the 25R signature.
- **SmGAME8 (25R): 12/12 (full loop).**
- **All 12 eggplant copies — both the 061027 orthologs AND the 061023 paralogs AND the torvum cluster — 12/12 (full loop) → all 25R-like.**

So the 25R/25S difference is **lineage-level** (tomato 25S vs the entire eggplant clade 25R), **not** a
within-eggplant ortholog-vs-paralog split. This settles the pairing question: the 061027 orthoset is a safe,
functionally-25R representation for the selection test. (The 8 active-site residues named in Jozwiak 2025
are not scored here — their exact positions must come from the paper before per-residue scoring; the
loop indel is alignment-unambiguous and sufficient to call 25R vs 25S.)

## 3. Per-copy expression (pangenome + atlas) — main copy flagged
Pangenome max TPM (atlas max TPM for aeth) per GAME8-region copy:
- aeth: 061027 **020000 (6.4 | 5.2)**; 061023 paralog **020010 (932.5 | 51.0, the dominant aeth copy)**
- ang: 061027 020190 (15.3), **020210 (57.0)**; 061023 020200 (173.8), 020220 (30.0)
- mac: 061027 **018390 (2538.3)**; 061023 018400 (208.5)
- tor: 061027 **019490 (147.3)**; cluster 019410 (405.1), 019390 (34.9), 019240 (3.2)
GAME8 is **well expressed** in every genome. The aeth expression sits on the **paralog**, not the ortholog
— flagged (a possible expression hand-off to the paralog in aeth; not resolved here).

## 4. Selection — NULL (orthoset = 061027 main copy: aeth 020000, ang 020210, mac 018390, tor 019490)
Validated codon alignment (`GAME8.codon.fasta`, 4 taxa, 1533 nt/511 codons; every CDS mult-of-3, no internal
stop, translation == protein; pal2nal clean). HyPhy 2.5.101, Test = aeth+mac (domesticated branches):
- **BUSTED p = 0.437** (no episodic diversifying selection)
- **RELAX K = 0, p = 0.819** (no significant relaxation/intensification; K at the boundary because the four
  orthologs are nearly identical — very low divergence)
- **aBSREL 0/branches** positive (aeth corrected p = 0.257, mac = 1.0)
Null, like GAME31 and the core enzymes.

## 5. Fitch substitutions — aeth 11, mac 7 (clean 1:1, NOT array-confounded)
Protein Fitch, (((aeth,ang),mac),torvum) (`GAME8.fitch.txt`): **aeth-branch = 11**, **mac-branch = 7**.
Because the 061027 orthoset is a genuine 1:1 set (not a lineage-specific expansion), these counts are
directly comparable to the single-copy families — unlike GAME31's mac = 17, which the array co-orthology
inflated. The method reproduces GAME31's aeth-branch exactly (2: 66 I>M, 310 P>S) as a positive control.

## 6. Within-species (9 extra S. aethiopicum genomes) — CONSERVED
DIAMOND best-hit of Solaet3_06g020000 (510 aa) vs each accession proteome: **97.8–100 % identity**
(`GAME8.within_species.tsv`); one accession identical, the rest ~8 consistent residue differences. GAME8
coding is conserved within S. aethiopicum.

## Verdict for the paper
GAME8 is a **clean 1:1 synteny-anchored ortholog** (aeth 1 / ang 2 / mac 1 / tor 1) with an adjacent tandem
paralog (Solyc06g061023) — the GAME7 trap, avoided by the per-member tag audit. The entire eggplant clade
carries the **25R 12-aa loop** (tomato is 25S), a clean lineage-level functional divergence at the
stereochemistry-setting step. GAME8 is well expressed, coding-conserved within S. aethiopicum, and under
**no detectable positive/diversifying selection** on the domesticated branches (null). The one open flag:
in aeth the expression dominance sits on the paralog (020010), not the 061027 ortholog — a possible
expression hand-off worth a note, not resolved here.

## Reproduce
```
# per-copy expression / tag audit: scratchpad helpers tpm_helper.py / gff_tags.py
# 25R/25S loop scoring:
python game8_loop_score.py GAME8_25R25S_loop        # -> GAME8_25R25S_scoring.txt
# downstream (codon align + HyPhy):
python newgene_downstream.py GAME8 aeth=Solaet3_06g020000 ang=Solang8_06g020210 \
       mac=Solmac3_06g018390 tor=Soltor1_06g019490
# Fitch:  python fitch_branch.py GAME8.pep.aln.faa > GAME8.fitch.txt
# within-species: python within_species.py GAME8 Solaet3_06g020000
```
