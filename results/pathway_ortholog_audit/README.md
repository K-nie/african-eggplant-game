# Ortholog audit of every kept pathway locus, GAME9 and the removed GAME17/GAME18 (2026-12-23)

## Question

GAME17 and GAME18 were removed because no genome has an ortholog of either (`results/game17_18_orthology`). This
audit applies the same three tests to every locus the pathway analyses use (GAME1, GAME2, GAME4 chr10, GAME6, GAME7,
GAME11, SGT1, SGT2, SGT3), to GAME9, and to the copies that inflated the copy-number tables. It asks whether each kept
locus passes the tests that GAME17 and GAME18 failed. GAME17 and GAME18 are rerun through the same pipeline for a
like-for-like comparison.

## Answer

All 34 pathway loci in use, and the 4 GAME9 loci, pass the three core tests:
1. Their reverse best hit in ITAG4.0 is the tomato pathway gene.
2. In the gene tree they group with that tomato gene to the exclusion of every other tomato gene.
3. They lie at the syntenic position.

The 34 loci are 9 families × 4 genomes, minus *S. torvum* GAME4 and GAME7, which have no ortholog.

All 8 GAME17/GAME18 candidates fail the tree test and the positional test in every genome, and GAME17 also fails the
reverse-hit test in every genome.

Several stricter versions of the tests fail for known reasons; see the strict-test failures below. The two
inventory "extra copies", the GAME4 chr8 copies and the *S. torvum* gene listed as GAME7 are not at the syntenic
position (*S. torvum* GAME7 also fails the tree and reverse-hit tests).

`audit_summary.tsv` has one row per locus. `audit_table.tsv` has full detail: reverse-hit bitscores, nearest tomato
genes, MCScanX block ids, positional set and tree sister.

## Tests (definitions)

The tomato gene of each family is the ITAG4.0 gene the reference protein maps to at 100% identity
(`results/game17_18_orthology/1a_ref_check`):

| family | tomato gene |
|---|---|
| GAME1 | Solyc07g043490 |
| GAME2 | Solyc07g043410 |
| GAME4 | Solyc12g006460 |
| GAME6 | Solyc07g043460 |
| GAME7 | **Solyc07g062520** (see caveat 1) |
| GAME11 | Solyc07g043420 |
| SGT1 | Solyc06g007980 |
| SGT2 | Solyc09g061860 (94.5% to ATO74555.1; no ITAG4.0 gene closer) |
| SGT3 | Solyc04g071540 |
| GAME9 | Solyc01g090340 (Cárdenas et al. 2016) |

1. **Reciprocal best hit.**
   - Forward: DIAMOND 2.2.5 `blastp --very-sensitive -e 1e-5` of the tomato gene against each longest-isoform
     proteome.
   - Reverse: each audited locus against ITAG4.0. The best HSP per pair is kept and pairs are ranked by bitscore.
   - Two readings are reported:
     - *reverse best hit* = the tomato gene is the locus's best hit (the core test).
     - *strict RBH* = also the locus is the tomato gene's best forward hit in its genome.
2. **Tree.**
   - The sequence set, built by `01_searches_and_sets.py`:
     - the tomato gene, its top 5 ITAG4.0 hits, and the top 5 reverse hits of every audited locus;
     - the top 10 forward hits per genome and all audited loci;
     - tomato genes collinear with any eggplant tip, kept if bitscore ≥ 100 to the tomato gene;
     - outgroup = the weakest ITAG4.0 hit with ≥ 60% query coverage.
   - MAFFT 7.526 L-INS-i, trimAl 1.5.rev1 `-automated1`, IQ-TREE 3.1.3 `-m MFP -B 1000 -alrt 1000`, rooted on the
     outgroup.
   - Pass if the smallest clade holding the locus and the tomato gene contains no other tomato gene. Support =
     SH-aLRT/UFBoot of that clade.
3. **Synteny.** The existing MCScanX runs against ITAG4.0 are used: *S. aethiopicum*
   `docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity`; the others are the chain-C runs in
   `results/phase1b_pangenome/_label_audit_inputs/mcx_<sp>/`.
   - *Collinear* = the tomato gene is among the locus's collinear partners (block id given).
   - *Syntenic position* (the core test) = the locus is collinear with the tomato gene or a tomato gene within 3 genes
     of it, or lies within 3 genes of such a collinear eggplant gene, extended along a tandem array of genes from the
     same tree clade.

The positional reading is needed for two reasons:
- MCScanX keeps one member of a tandem array. In the SGT1 array of *S. aethiopicum* and *S. anguivi*, the collinear
  member is Solaet3_06g003140 / Solang8_06g003170.
- At GAME7, the eggplant genes are collinear with Solyc07g062510, the tandem neighbour of Solyc07g062520.

This is the test GAME17 and GAME18 failed: their syntenic positions are empty.

## Results by family

| family | genomes with an ortholog (locus) | core tests | strict-test notes |
|---|---|---|---|
| GAME1 | 4/4 | pass | all strict tests pass |
| GAME2 | 4/4 (*S. torvum* Soltor1_07g014590) | pass | *S. torvum*: strict RBH fails; forward best hit is Soltor1_10g021360 because the chr7 model is truncated (318 vs 779 bits) |
| GAME4 | 3/4 (chr10; *S. torvum* none) | pass | *S. aethiopicum* and *S. macrocarpon*: strict RBH fails; the chr8 copy scores 1–2 bits higher forward |
| GAME6 | 4/4 (*S. macrocarpon* Solmac3_07g016120) | pass | all strict tests pass |
| GAME7 | 3/4 (*S. torvum* none) | pass | strict collinearity fails in all three; collinear partner is Solyc07g062510, adjacent to Solyc07g062520 |
| GAME11 | 4/4 | pass | all strict tests pass |
| SGT1 | 4/4 | pass | *S. aethiopicum*/*S. anguivi* tested copies are tandem-array members; another array member is the collinear one |
| SGT2 | 4/4 | pass | all strict tests pass |
| SGT3 | 4/4 | pass | all strict tests pass |
| GAME9 | 4/4 | pass | *S. torvum*: collinear copy is Soltor1_01g025880, 3 genes from Soltor1_01g025910 |
| GAME17 (removed) | 0/4 | fail | reverse best hit Solyc04g008310 in all four; tree: not with Solyc07g043480 alone; not at the syntenic position |
| GAME18 (removed) | 0/4 | fail | tree: not with Solyc07g043500 alone; not at the syntenic position; *S. torvum* reverse best hit Solyc11g007480 |

Tree support for the tomato-gene-only clade: GAME1, GAME2, GAME4, GAME6 100/100; GAME7 93.1/92; GAME11 97.1/99;
SGT1 95.3/89; SGT2 99/100; SGT3 99.4/100; GAME9 99.9/100.

## The extra copies (item 1 of the 2026-12-23 decisions)

| locus | reverse best hit | tree | syntenic position | verdict |
|---|---|---|---|---|
| GAME6 *S. macrocarpon* Solmac3_04g017210 (chr4) | Solyc07g043460, 166 bits (658-bp gene model, a fragment) | inside the GAME6 lineage, sister to *S. torvum* GAME6 (76.2/88); the *S. macrocarpon* ortholog Solmac3_07g016120 groups with *S. aethiopicum*/*S. anguivi* (92.5/96) | no (no collinear partner; not the forward best hit) | GAME6-lineage paralog fragment, not a copy of the ortholog |
| GAME2 *S. torvum* Soltor1_10g021360 (chr10) | Solyc07g043410, 779 bits | sister to the syntenic *S. torvum* copy Soltor1_07g014590 (49.3/88) | no (no collinear partner) | non-syntenic GAME2-lineage gene; the tree reads it as an *S. torvum*-specific duplicate, but SH-aLRT support is weak (49.3) |

Copy numbers corrected:
- GAME6 *S. macrocarpon* 2 -> 1; GAME2 *S. torvum* 2 -> 1.
- Files: `Table3_GAME_inventory.tsv`/`.xlsx`, `Fig11_game_copynumber.csv`, Figure 4a.
- GAME4 keeps its orthogroup count (5/4/5/1, asterisk). The orthologs are 1/1/1/0; the four chr8 copies form their
  own clade, sister to the chr10 orthologs (64/81), and are not at the syntenic position.

*S. torvum* Soltor1_07g022970 was drawn as GAME7 in Figure 1d. It fails all three tests (reverse best hit and tree
partner Solyc07g055350, 99.1/100) and was removed from the locus table (S21) and the figure. The inventory already
gave *S. torvum* GAME7 = 0.

## Caveats

1. **Tomato GAME7 is Solyc07g062520 by the reference protein, but the repo uses Solyc07g062510.**
   - NP_001352907.1 (GAME7) is 100% identical to Solyc07g062520. Solyc07g062510 is the adjacent tandem paralog
     (86.7%).
   - The eggplant GAME7 orthologs group with Solyc07g062520 alone (93.1/92), and Solyc07g062510 is the sister of that
     clade (96.7/99).
   - Table 3 and README 30 name Solyc07g062510 as tomato GAME7, and Table 6 polarises GAME7 with Solyc07g062510.
   - Not changed here; it needs a decision. The 3-taxon GAME7 codon tests contain no tomato sequence and are
     unaffected.
2. **The per-family GAME2 codon test (S6) and the *S. torvum*-matched per-branch fit (Figure 8c) use the *S. torvum*
   chr10 gene Soltor1_10g021360**, not the syntenic Soltor1_07g014590 (`_pathway/pathway_manifest.tsv`).
   - GAME2_sub01 (S7) uses Soltor1_07g014590.
   - The chr10 gene is a GAME2-lineage gene, so the test is not run on an unrelated paralog, but it is not the
     positional ortholog.
   - Not rerun.
3. **The tree test alone cannot separate a lineage-specific duplicate from the ortholog.** The GAME2 chr10, GAME6
   chr4 and GAME4 chr8 copies pass it. The positional test is what separates them.
4. **The GAME18 tree here lacks Solyc02g065670.** That gene is outside the top-5 reverse hits because the ITAG4.0
   model is truncated. For the same reason the three chr12 GAME18 candidates pass the reverse-hit test here; with the
   full-length model they fail it (`results/game17_18_orthology`, 1b sensitivity). The GAME17/GAME18 verdict rests on
   that analysis; these rows are a like-for-like comparison.
5. Identity "NA" for Solmac3_04g017210: the fragment is outside the top 25 forward hits of tomato GAME6.

## Commands (from `analysis/`)

```bash
python3 scripts/pathway_ortholog_audit/01_searches_and_sets.py      # DIAMOND searches + tree sets (config: audit_config.tsv)
bash scripts/pathway_ortholog_audit/02_trees.sh                     # MAFFT / trimAl / IQ-TREE, 4 in parallel
python scripts/pathway_ortholog_audit/03_verdict.py  # three tests + verdict -> audit_table.tsv
python scripts/pathway_ortholog_audit/04_summary.py  # audit_summary.tsv
```

Proteomes: the longest-isoform files of `results/game17_18_orthology/proteomes` (rebuild with its
`01_longest_isoforms.py`).

## Software

DIAMOND 2.2.5, SeqKit 2.13.0, MAFFT 7.526, trimAl 1.5.rev1, IQ-TREE 3.1.3 (env `eggplant-phase1`); Biopython
(Bio.Phylo) under Python 3.12.3 (miniconda base) for the tree tests.

## Outputs

- `audit_summary.tsv`: one row per locus.
- `audit_table.tsv`: full detail.
- `<family>/`: `set.faa`, `set.mafft.faa`, `set.mafft.trimal.faa`, `tree.treefile` / `.contree` / `.iqtree`,
  DIAMOND tables `fwd_<species>.tsv`, `rev_vs_itag4.tsv`, `anchor_vs_itag4.tsv`, and `outgroup.txt`.
- `trees.log`.
