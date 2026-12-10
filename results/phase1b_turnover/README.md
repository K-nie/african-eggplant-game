# Phase 1b — pathway gene turnover by class (conserved core vs duplicating periphery)

> **SECOND PASS (2026-11-09): tomato-rooted recount with E8 + GAME8 finalised.**
> Ordered Sankoff on the **tomato-rooted** 5-taxon tree `((((aeth,ang),mac),torvum),tomato)` (tomato =
> canonical single-copy ortholog = 1 for every gene). Table: `Table_P1b_turnover_tomato_rooted.tsv`;
> script: `scripts/91_phase1b_turnover_tomato_rooted.py`.
> - **Validation:** re-running the ingroup-only 4-taxon tree reproduces the first pass **exactly**
>   (core 0.571, periphery 0.833, sterolGT 1.333) — the Sankoff is correct.
> - **E8 + GAME8 added.** GAME8 = clean 1:1 ortholog 1/2/1/1 → turnover 1 (ang dup). E8 = no clean
>   ortholog, scored conservatively 1/1/0/1 (present aeth/ang/tor, **lost in mac**) → turnover 1.
> - **Clade-level losses now count.** The tomato root makes two things visible that the ingroup-only tree
>   could not: a clade-wide **loss** (GAME25: all ingroup 0, tomato 1 → **turnover 1**, was 0) and the
>   clade-**stem expansion** of the big array (GAME31: tomato 1 → clade 2/2/4/4 → **turnover 5**, was 2).
> - **Result (tomato-rooted):** **core 0.625 · periphery 1.571 · sterolGT 1.333** events/gene. The
>   periphery-vs-core gap **widens** from 0.83-vs-0.57 (ingroup-only) to **1.57-vs-0.63** — the direction is
>   unchanged and **strengthened**: conserved biosynthetic core, duplicating / turning-over detox+regulator
>   periphery (the GAME31 and SGT1 arrays dominate the periphery signal).
> - Still **descriptive** (n=18 genes, 5 taxa). The powered test remains the pangenome extension (below).

---

## First pass (ingroup-only) — retained for the record

**Question.** Is the "conserved core, duplicating periphery" pattern a *result*,
not a nuisance? Measure lineage-specific duplications and losses per gene, grouped by class, and test
whether the periphery turns over faster than the core.

**Method.** Ordered Sankoff (cost |i−j|) on the rooted 4-taxon species tree
`((aethiopicum,anguivi),macrocarpon,torvum)`; turnover = Σ per-branch |copy-number delta|. True-ortholog
counts (GAME4/GAME7 corrected). `Table_P1b_turnover_by_class.tsv`.

**Result (direction consistent, magnitude modest).**
- **core** (n=7): mean **0.57** events/gene — mostly 0–1 (GAME6 mac dup; GAME2 tor dup; GAME4/GAME7 tor loss).
- **periphery** (detox+regulator+scaffold, n=6): mean **0.83** — GAME31 (2/2/4/4) = 2, GAME17/GAME18 losses, GAME9 tor dup.
- **sterol GT** (n=3): mean **1.33** — driven by SGT1 (5/5/1/1).
The big copy-number expansions (SGT1, GAME31) are in the **non-core** classes; the core is near-static.
So the pattern's **direction supports the hypothesis**: the biosynthetic core is single-copy/conserved,
the tailoring/detox and sterol-GT periphery expands and contracts.

**This is descriptive, NOT a powered test.** n = 4 taxa, 17 genes; no statistics are justified at this n
(the periphery-vs-core difference, 0.83 vs 0.57, could be noise). Two things also understate the periphery:
1. **E8 and GAME8 excluded** (provisional array counts). Both are expanded arrays, so including them would
   *raise* periphery turnover — finish their ortholog-copy calls, then re-run.
2. **GAME25's loss is not counted here.** It is 0/0/0/0 within the clade (0 within-clade turnover), but it is
   a clade-level **loss** of a detox gene (present in tomato, deleted in the clade — see GAME25 README).
   Adding tomato as an outgroup to the tree would capture this loss (and GAME31's chr1-array origin),
   strengthening the periphery signal.

**The powered test = the pangenome extension (NOT started, per instruction).** Requirements:
- Data: SolPanGenomics annotations + proteomes for the ~20+ Solanum pangenome species already downloaded
  as TPM (`data/pangenome_expression/`) but the **GFF3 + protein FASTA per species** are needed (the
  annotation tarballs, as for the 9 extra S. aethiopicum genomes) — a download of the SolPanGenomics
  annotation set.
- Per gene × species: synteny+tree-anchored ortholog copy number (the Phase-1 anchoring pipeline run at
  pangenome scale — the array genes need the tree per species, not best hit).
- Analysis: Sankoff (or a birth–death duplication/loss model, e.g. CAFE) on the pangenome species tree;
  test turnover-rate ~ gene class with a phylogenetically-aware model (phylANOVA / mixed model), which the
  larger n makes meaningful.
- Compute: ortholog calling across ~20 species × ~17 genes (array genes dominate the cost); a few CPU-hours.

**Verdict.** Worth pursuing: the direction is right and it could carry the paper even if the
atlas-plant–organ Phase-2 test is null. Of the three needs, (a) E8/GAME8 counts finalised and (b) a
tomato-rooted tree to count clade-level losses (GAME25) are **DONE** (see the SECOND PASS header above);
(c) the pangenome extension for power remains (not started — post-Gate-2).
