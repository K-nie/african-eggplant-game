# Label audit: multi-identifier fix and rebuild (2026-12-07)

## What and why

S23 classifies every *S. aethiopicum* gene that carries a `sollyc4.0_ID` label against MCScanX synteny to tomato
ITAG4.0 (CONCORDANT / DISCORDANT / UNRESOLVED). The published code compared the whole `sollyc4.0_ID` string, after
removing one `.N` version suffix, with the syntenic partner. A label can list several tomato identifiers
(`Solyc07g062510.2, Solyc07g062520`) and identifiers can carry two-level suffixes (`.5.1`), so a gene whose syntenic
partner was one of its own listed identifiers could never be CONCORDANT (example: GAME7, Solaet3_07g036450).

**Fix** (`scripts/phase1b_pangenome/pg_labels.py`, used by every downstream script):
- identifiers = the label split on `,`, every trailing version suffix removed;
- CONCORDANT if any identifier is a syntenic partner; DISCORDANT if the gene has syntenic partners but none is
  listed; UNRESOLVED if it has none;
- an identifier group (the genes sharing a label, used in S24–S27) contains every gene that lists the identifier,
  so a multi-identifier gene belongs to each group it names; the syntenic copy of identifier X is the gene in the
  group whose partners contain X; the reference identifier of a gene is its matched identifier, else the first
  listed.
For single-identifier genes these rules equal the published ones.

To separate the bug from everything else, the chain was run three ways:

| chain | synteny recipe, other three genomes | code | purpose |
|---|---|---|---|
| A | original (MCScanX on the DIAMOND 2.2.5 genome-vs-tomato hits) | published (git HEAD) | must reproduce the published S23–S27 |
| B | original | fixed | effect of the fix alone |
| **C** | **uniform: the recipe of the committed aeth file, built on the Mac** | **fixed** | **numbers for the paper** |
| Ccl | as C, synteny built on GLBRC HTCondor | fixed | platform check |

`scripts/phase1b_pangenome/pg_run_chain.py <A|B|C|Ccl>` runs a chain in a sandbox (`_chains/<X>/`) with
path-redirected copies of the scripts; the logic is untouched, and the run fails if any real output file changes.

## Provenance of each input (recovered from the original run transcripts)

The 2026-11-15 scratchpad that held the DIAMOND and MCScanX outputs was deleted, so every input was rebuilt from
the commands recorded in the session transcripts (2026-11-04 and 2026-11-15) and checked against the published
outputs.

| step | genomes | binary | command |
|---|---|---|---|
| aeth↔tomato synteny (S23, S25) | aethiopicum | DIAMOND **2.1.24** (`busco_env`, osx-64) | all isoforms of the genome (`seqkit replace` headers → gene id) + all ITAG4.0 proteins (headers → gene id); `diamond blastp -q at.pep -d at -o at.blast --outfmt 6 -e 1e-10 --max-target-seqs 5 --more-sensitive --quiet -p 6`; MCScanX 1.0.0 defaults (`-s 5 -m 25`); gff = chr1–12 genes + tomato chr01–12 genes |
| best-hit search (S24, S26, S27, A5c, A5d, A6) | all four | DIAMOND **2.2.5** (`eggplant-phase1`) | `diamond blastp -q data/genomes/<g>/<G>_proteins.fasta -d ITAG4.0_proteins --max-target-seqs 5 -e 1e-5 --outfmt 6 qseqid sseqid bitscore pident length --quiet --threads 4` |
| other-genome synteny, published (chains A, B) | anguivi, macrocarpon, torvum | — | MCScanX 1.0.0 on gene-level best-bitscore pairs from the 2.2.5 genome-vs-tomato hits (no all-vs-all): `pg_orig_mcscanx_3genomes.py` |
| other-genome synteny, uniform (chains C, Ccl) | anguivi, macrocarpon, torvum | DIAMOND **2.1.24** | the aeth recipe above: `pg_synteny_allvsall.sh build` then `run <genome> <code> <dir> <diamond> <MCScanX>` |
| Pfam domains (full-length test, S24) | aethiopicum | HMMER 3.4 | `hmmsearch --cut_ga --noali --domtblout` vs Pfam-A (current release, 53,275 models, md5 `6e925db02e11287543aa782d491cd44a`); chr1–12 longest isoforms (16 HTCondor chunks, cluster 155034) + the 24 S24 copies on unplaced contigs (Mac); GAME4 copies by `hmmscan --cut_ga` |
| gene FST (H3) | aethiopicum | bcftools 1.24 | `pg_a5_h3_fst.py` on `reseq.snps.filtered.vcf.gz` (md5 `8bcd6e8b…`, cluster copy identical), HTCondor cluster 155027; per-gene FST does not depend on the classes and is reused by every chain (`pg_h3_from_pergene.py` runs the script's own post-processing) |
| OrthoFinder (A5c same-orthogroup) | all four | DIAMOND **2.2.5** | OrthoFinder 3.1.2 `orthofinder -f of_input -t 10 -a 4`; its DIAMOND call: `diamond blastp --ignore-warnings -d DB -q INPUT -o OUT --matrix BLOSUM62 --gapopen 11 --gapextend 1 --more-sensitive -p 1 --quiet -e 0.001 --compress 1` (run 2026-08-19) |

Two steps of the S24 build had never been committed; they are recovered verbatim:
`pg_orig_a5b_synblock.py` (2026-11-15 21:51 UTC, `syn_block_class`) and `pg_orig_s24_write.py` (22:08 UTC). S24 is
built as: A5b table → `pg_orig_a5b_synblock.py` → `pg_orig_s24_write.py` → `pg_s24_fulllen_hmm_apply.py` →
`reconcile_supp_tables_2026-12-03.py` (S24 part) → `pg_s24_header.py` (2026-12-08, chains B/C/Ccl: a self-contained
column description, counts read from the table, no internal references). S23, S25 and S26 are packaged by `pg_package_s23_s25_s26.py`
(self-test: reproduces the published S25 and S26 byte for byte and the S23 body).

**Checks on the rebuilt inputs.** The 2.2.5 genome-vs-tomato hit counts (anguivi 128,204, macrocarpon 126,396,
torvum 126,094) and the original-recipe collinearity line counts (27,129 / 26,744 / 26,858) equal those printed in
the 2026-11-15 transcript. The uniform recipe run on the Mac reproduces the committed `aeth_tomato.collinearity`
**byte for byte**.

## Chain A reproduces the published package

Byte-identical to git HEAD: S24, S25, S26, S27, `Fig9_label_audit.csv`, Table_A5b/A5c/A5d/A6 and the
a5/a5b/a5c/a5d/a6/H3 json outputs. Differences:
- **S23 `block` column, 2–4 of 27,824 rows, varying between runs.** For a CONCORDANT gene whose partner sits in two
  blocks, the published code reports `next(b for (t, b) in partners if t == label)` over a Python set, whose order
  depends on the per-process string-hash seed. Classes and all counts are unaffected. The fixed code iterates
  `sorted(partners)` and is deterministic.
- `a5b_fulllen_hmm.json` `domtbl_domains` / `genes_with_any_domain`: the rebuilt scan covers every protein, not only
  the D+C subset; the full-length test (OR 2.58) is identical.

## Results (every number cited in the text)

| metric | published | A | B | **C (paper)** | Ccl |
|---|---|---|---|---|---|
| class % C/D/U | 61.3/7.4/31.3 | 61.3/7.4/31.3 | 64.3/4.4/31.3 | **64.3/4.4/31.3** | 64.3/4.4/31.3 |
| H2 OR, silent (p) | 2.64 (4.0e-56) | 2.64 | 2.67 (5.6e-38) | **2.67 (5.6e-38)** | 2.67 |
| H2 OR, full-length (Pfam ≥80%) | 2.58 | 2.58 | 2.58 | **2.58** | 2.58 |
| H1 OR, specialised (p) | 1.77 (0.041) | 1.77 | 2.03 (0.031) | **2.03 (0.031)** | 2.03 |
| H3 OR, FST outlier (p) | 0.88 (0.29) | 0.88 | 0.84 (0.26) | **0.84 (0.26)** | 0.84 |
| labels ≥2 copies, exactly 1 syntenic | 1,385 | 1,385 | 2,265 | **2,265** | 2,265 |
| mismatches / P(best ≠ syntenic) | 382 / 27.6% | same | 509 / 22.5% | **509 / 22.5%** | 509 / 22.5% |
| best hit UNRESOLVED (dispersed) | 346 | 346 | 445 | **445** | 445 |
| same orthogroup | 166 | 166 | 199 | **199** | 199 |
| bitscore margin <1% / median | 18.8% / 11.6% | same | 20.8% / 11.3% | **20.8% / 11.3%** | same |
| P_orth aeth/ang/mac/tor (%) | 28.9/28.3/30.1/31.5 | same | 24.0/23.9/24.6/26.9 | **24.0/24.5/22.8/25.7** | 24.0/24.5/22.9/25.7 |
| P_all ang/mac/tor (%) | 27.3/28.9/30.6 | same | 22.6/22.8/25.8 | **22.3/21.3/24.3** | 22.3/21.3/24.3 |
| ortholog-block mismatches | 358 | 358 | 471 | **471** | 471 |
| silent flips / rate | 98 / 27.4% | same | 130 / 27.6% | **130 / 27.6%** | same |
| median TPM fold (both expressed) | 2.73 | 2.73 | 3.02 | **3.02** | 3.02 |
| syn- vs best-silent: all / recent / older | 67 v 31 / 31 v 7 / 11 v 13 | same | 88 v 42 / 37 v 11 / 20 v 14 | **88 v 42 / 37 v 11 / 20 v 14** | same |
| dated / recent pairs | 236 / 164 | same | 305 / 196 | **305 / 196** | same |
| FST-outlier flips | 12/352 | same | 17/460 | **17/460** | same |
| ω two-fold | 19/200 | same | 25/252 | **25/252** | same |

Underlying denominators: n_labels (all blocks) ang/mac/tor A 1,314/1,310/1,382, B 2,112/2,220/2,207, C
2,203/2,311/2,294; n_labels (orthologous blocks) aeth/ang/mac/tor C 1,960/1,872/1,931/1,976.

**Effect of the recipe change alone (C − B, same fixed code), the three other genomes:** P_orth anguivi +0.6,
macrocarpon −1.8, torvum −1.2 percentage points; P_all −0.3, −1.5, −1.5. The *S. aethiopicum* numbers are identical
in B and C because its synteny file is the same.

**Class counts (chains B, C).** CONCORDANT 17,900 (64.33%), DISCORDANT 1,219 (4.38%), UNRESOLVED 8,705 (31.29%) of
27,824. Exactly 833 genes move from DISCORDANT to CONCORDANT and no other transition occurs. Counting from published
S23, where `syn_tomato_partner` shows one partner per gene, finds 753 (748 multi-identifier + 5 single-identifier).
The other 80: 78 multi-identifier and 1 single-identifier genes whose matching partner is a second syntenic
partner not shown in S23 (217 of the 833 genes have more than one partner), and 1 multi-identifier gene that matches
only after removing a two-level suffix (`.N.N`).

## Platform check (chain Ccl and the cluster rebuild)

Same `.pep` input files (built on the Mac), same DIAMOND 2.1.24, MCScanX 1.0.0 and `-p 6`; the cluster jobs
(HTCondor cluster 155096) returned their raw hit files.
- **Chain C vs Ccl:** 25 of 27 tracked metrics identical; S23, S24, S25, S27 and the gene-structure counts
  identical. One number moves: *S. macrocarpon* P_orth 441/1,931 = 22.84% (C) vs 441/1,930 = 22.85% (Ccl), shown as
  22.8 vs 22.9 (S26 and the Figure 10 panel b source data carry the difference).
- **Collinearity, cluster vs Mac:** blocks identical in number for all four genomes (aeth 1,142, anguivi 1,143,
  macrocarpon 1,116, torvum 1,120). Anchor pairs differing: aeth 6 of 31,288 (genome↔tomato 2 + 2 of 24,785, also vs
  the committed file), anguivi 0, macrocarpon 6 of 31,020 (3 + 3 of 24,800), torvum 0.
- **Raw DIAMOND hits, cluster vs Mac:** identical row counts; 10–14 lines differ per genome out of ~320,000,
  mostly tomato–tomato hits (aeth 2, torvum 3, anguivi and macrocarpon 0 genome–tomato). The differing hits are
  **not ties**: e.g. query Solyc02g014035 keeps a target with bitscore 280 on the Mac and a different one with 248 on
  the cluster. The Mac is an Apple M2 Pro (arm64) running the x86-64 conda DIAMOND under Rosetta 2, which has no
  AVX2; the cluster runs the AVX2 code path. Differences in DIAMOND's heuristic seed/extension stage between the two
  code paths are the likely source; tie-breaking is ruled out.
- Paper numbers use the Mac builds, the platform of the committed aeth file.

## Gene structure (S27 `structure_departs`)

Rule (`pg_build_s27.py`): a copy departs the tomato gene structure when the tomato gene has ≥1 intron and the copy
has 0 introns or fewer than half the tomato count; `both / syn / best / neither`; NA when tomato has no CDS model; a
copy without a CDS model does not depart. Intron count = CDS records − 1. **Primary (from 2026-12-07): the copy's
longest isoform** (largest total CDS length). Sensitivity: CDS records summed over all isoforms (the published
rule; 2,729 *S. aethiopicum* genes have >1 isoform; 130 of the 471 pairs involve one). Exact two-sided binomial
test of syn-only vs best-only (`pg_structure_departs.py`). Recent = Ks between copies < 0.21.

| chain C (471 pairs) | primary: longest isoform | sensitivity: summed isoforms |
|---|---|---|
| all | syn 73 vs best 11, both 10, neither 377 (p = 2.3e-12) | 68 vs 10, 9, 384 (p = 9.7e-12) |
| recent (196) | 20 vs 3 (p = 0.00049) | 18 vs 3 (p = 0.0015) |
| older (109) | 20 vs 4 (p = 0.0015) | 20 vs 3 (p = 0.00049) |
| undated (166) | 33 vs 4 (p = 1.1e-06) | 30 vs 4 (p = 6.2e-06) |

Published S27 (358 pairs, summed rule): 51 vs 7 (p = 2.4e-09); with the longest isoform 55 vs 7.

## Outputs

- `docs/manuscript/PLOS_supporting_datasets/S23_Dataset.tsv` … `S27_Dataset.tsv` (chain C; S23 header now states
  the multi-identifier rule; S27 gains `introns_best_summed`, `introns_syn_summed`, `structure_departs_summed`).
- `results/phase1b_pangenome/`: Table_A5, A5b, A5c, A5d, A6, the a5*/a6 json files, `a5_h3_pergene_fst.tsv`.
- `results/figures/Fig9_label_audit.{png,pdf,tiff}`, `results/source_data/Fig9_label_audit.csv`,
  `figures_G3/Fig9_genome_wide_audit.{tif,pdf}` (`python scripts/g3_figures.py fig9`: Arial, 600 dpi,
  6.71 × 7.17 in). Panel c: legend above the bars (headroom; the tallest bar now reaches it). Panel d: the GAME4
  arrow is removed and "GAME4" sits directly above its bar. Panel a: thin space in "S. aethiopicum" (mathtext).
- Inputs of the paper build: `results/phase1b_pangenome/_label_audit_inputs/` (not version-controlled; rebuild with
  the commands above).

## Reproduce

```
python scripts/phase1b_pangenome/pg_rebuild_inputs.py            # <code>_sl.gff (+ validation vs committed aeth gff)
bash scripts/phase1b_pangenome/pg_orig_a5b_diamond.sh <dir> .   # DIAMOND 2.2.5 genome-vs-tomato hits
python scripts/phase1b_pangenome/pg_orig_mcscanx_3genomes.py <dir>   # chains A/B synteny
bash scripts/phase1b_pangenome/pg_synteny_allvsall.sh build <dir>; ... run <genome> <code> <dir> <diamond 2.1.24> <MCScanX>
python scripts/phase1b_pangenome/pg_run_chain.py A|B|C|Ccl
COLS=published,A,B,C,Ccl python scripts/phase1b_pangenome/pg_compare_fix.py <dirs>
python scripts/phase1b_pangenome/pg_structure_departs.py docs/manuscript/PLOS_supporting_datasets/S27_Dataset.tsv
python scripts/g3_figures.py fig9
```
Cluster submit files: `cluster/offload_20261207/` (h3_fst, pfam_scan, synteny_c, power; audit_rebuild.sub is the
superseded first synteny attempt with the wrong recipe, kept as a record).

## Versions

DIAMOND 2.1.24 (Mac `busco_env`, osx-64 under Rosetta 2; cluster `eggplant_offload`, linux-64) and 2.2.5
(`eggplant-phase1`); MCScanX 1.0.0 (bioconda); seqkit 2.13.0; HMMER 3.4; Pfam-A 53,275 models; bcftools 1.24;
Python 3.10.20, Biopython 1.88 (YN00), scikit-learn 1.7.2, scipy 1.15.2, numpy 1.26.4, matplotlib 3.4.3
(`eggplant-phase1`); OrthoFinder 3.1.2. GLBRC HTCondor 25.0.15, jobs restricted to AVX2 nodes.

## Caveats

- The S23 `block` value of the published file cannot be reproduced for 2–4 genes (hash order, above).
- The synteny of the other three genomes now uses a different recipe from the published one; C − B above gives the
  effect on each rate.
- DIAMOND results differ slightly between the Mac (Rosetta 2, SSE) and Linux AVX2 builds; one rounded number moves
  (22.8 vs 22.9).
