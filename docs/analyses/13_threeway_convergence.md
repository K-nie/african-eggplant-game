# Molecular route of independent Solanum domestications at GAME loci (complete)

**Status: complete (2026-09-13).** Integrated per-family table, both-changed sites
table, and a three-figure set are on disk. This is the convergence-vs-lineage-
specificity result for Paper 1 (plan Fig 5), reported as **descriptive** per the
pre-registered guardrail.

## Question

Three African *Solanum* lineages were domesticated for edible organs. Did the GAME
steroidal-glycoalkaloid pathway get retooled through the **same** molecular changes
each time (a shared domestication toolkit), or did each lineage find its **own**
route (lineage-specific solutions)?

## Scope and honest framing (read first)

Of the four genomes in the pathway ortholog set, **two are domesticated**
(*S. aethiopicum*, *S. macrocarpon*) and two are wild (*S. anguivi* = aethiopicum's
progenitor; *S. torvum* = outgroup). The third African domesticate, *S. melongena*,
is a genome-level comparator but is **not** in the single-copy GAME ortholog
alignments, so a species-level three-way convergence p-value across n=3 is **not
defined**. This is a **2.5-way, descriptive** design (the ".5" = aethiopicum's own
Gilo/Shum organ split). No inferential convergence claim across three species is made.

## Inputs

- `results/game_selection/_pathway/<FAM>/<FAM>.pep.aln.faa` — per-family single-copy
  protein ortholog alignments (MAFFT), 4 taxa (aeth, anguivi, mac, torvum); **GAME18
  has 3 taxa** (no torvum).
- `results/tables/Table_P1_organ_contrast.tsv` — aethiopicum Gilo-vs-Shum gene F_ST
  (README [12](12_organ_frequency_contrast.md)).
- `results/source_data/Fig10_selection_summary.csv` — per-family RELAX k / BUSTED q_BH
  (selection-scan README [21](21_game_selection_scan.md)).

> **Foreground correction 2026-10-09.** The RELAX test set was corrected to the two
> independent domesticates {aethiopicum, macrocarpon} vs wild {anguivi, torvum} (README 21).
> The `relax_k` column of `Table_P1_convergence.tsv` was updated to the recomputed values;
> `busted_q` is foreground-free and unchanged. The convergence (branch-substitution /
> both-changed) analysis itself is unaffected (parsimony on the fixed tree, no foreground).
> Note the figure's BUSTED-based selection axis is unchanged.

## Method

1. **Branch substitution burden.** Fitch-parsimony ancestral reconstruction on the
   fixed species tree `(((aethiopicum,anguivi),macrocarpon),torvum)`. Ancestral states
   at n1 = MRCA(aeth,anguivi) and n2 = MRCA(aeth,anguivi,mac). Substitution on the
   aethiopicum terminal branch = state(aeth) ≠ state(n1); on macrocarpon = state(mac)
   ≠ state(n2). These are the two **independent** domesticated branches. Columns with a
   gap/ambiguous residue in any taxon are skipped.
2. **Site-level convergent substitution.** At "both-changed" columns (substitution on
   both branches): convergent = same terminal residue, divergent = different; parallel
   (strict) = convergent with differing ancestors. If K (both-changed count) > 0, a
   permutation null (shuffle mac endpoints across both-changed columns, 10,000×) tests
   excess same-endpoint convergence.
3. **Locus-level triangulation.** Per family, three independent domestication axes:
   macrocarpon coding-substitution burden; aethiopicum organ-frequency divergence
   (gene F_ST); BUSTED diversifying-selection evidence (1 − q_BH). The figure's
   selection axis uses **BUSTED**, not RELAX k — SGT3's k = 48.4 is a non-significant
   (relax_p = 0.074) small-data long-branch blow-up and would swamp the scale; RELAX k
   is kept in the table with this caveat.

GAME18 (no outgroup) cannot polarise its macrocarpon branch and is excluded from the
pooled site-level test; its counts are reported descriptively (star-topology parsimony).

## Reproduce

```bash
python scripts/42_threeway_convergence.py   # reads the alignments + organ + selection
```

## Outputs

- `results/tables/Table_P1_convergence.tsv` — per family: n_cols, aeth_branch_sub,
  mac_branch_sub, both_changed, convergent, divergent, organ_fst, relax_k, busted_q;
  header comments carry the pooled site-level result.
- `results/source_data/convergence_bothchanged_sites.tsv` — every both-changed column
  (empty body here; K = 0).
- `results/figures/Fig_P1_convergence_{A_branch,B_triangulate,composite}.{pdf,png}`.

## Result

**Aethiopicum's GAME domestication carries no protein-coding signature.** Its GAME
orthologs are essentially identical to wild anguivi (0–2 aa/family; e.g. GAME4 = 0
aeth-branch substitutions). This is fully consistent with the organ frequency contrast
(the aethiopicum signal is allele-frequency / regulatory, README 12) and the mostly
non-significant pathway selection scans.

**Macrocarpon carries lineage-specific coding substitutions** on its independent branch
(1–14 per family; GAME4 highest at 14, GAME1 = 6, GAME7 = 5).

**Site-level convergence is structurally absent (K = 0).** Because aethiopicum has
~0 coding substitutions, there are zero sites where both independent branches changed,
so no shared-residue (parallel/convergent) substitution exists to test. This is a
negative result, not a non-significant one: the two domestications did **not** remodel
GAME through the same residues.

**Convergence is at the locus level, through different molecular routes.** **GAME4** is
the single locus implicated on all three independent axes — highest macrocarpon coding
burden (14), second-highest aethiopicum organ F_ST (0.36), and the only BUSTED
diversifying-selection hit (q_BH = 0.125). Two independent domestications (plus the
pathway-wide selection scan) converge on the same GAME4 locus (the CYP88B1 cytochrome
P450; Itkin et al. 2013), but via different mechanisms — macrocarpon through coding change, aethiopicum
through allele-frequency partitioning between the fruit and leaf crops.

## Caveats

- **Descriptive only.** 2.5-way design; melongena absent from the ortholog set. No
  species-level convergence p-value; the locus overlap has no powered hypergeometric
  null (10-gene pathway). Report GAME4 as a triangulated candidate, not a tested
  convergence.
- **aethiopicum ≈ anguivi** is a real, close progenitor–descendant relationship;
  protein-level identity is expected and is itself the finding (coding-invariant
  domestication), not a data artifact.
- **RELAX k not plotted** (SGT3 k = 48.4 is NS and unstable); BUSTED used for the
  selection axis.
- **RELAX/BUSTED are underpowered here — the non-rejections are a power limitation,
  not evidence of no selection (limitation, not a power sim).** Each family test runs
  on 4 taxa across shallow *Solanum* divergence, so the branch counts and substitution
  numbers are small; a test with this little signal has low power to reject the k = 1
  (no-shift) null even when a real selection-regime shift exists. The repeated
  "little power to reject k = 1" statement should therefore be read as a design
  limitation of the 4-taxon, shallow-divergence sample. A formal minimum-detectable-k
  power simulation (simulate under k = 2, 5, 10 on the empirical tree/branch lengths,
  count α = 0.05 rejections) would put a number on this floor; it was **not run** and
  is recorded here as the honest reframe. Treat every non-significant RELAX/BUSTED
  result as "not powered to detect," never as "selection absent."
- **The concatenated pathway-level RELAX/BUSTED scan is a sanity check, not a
  partitioned estimate (limitation).** The 5,359-codon concatenation pools
  heterogeneous GAME families under one shared ω/k, so a single family (e.g. the
  long-branch SGT3 blow-up) can dominate the pooled signal and the estimate is not
  interpretable per family. The interpretable selection axis is the **per-family
  battery**, and the concatenated scan should be demoted to a whole-pathway sanity
  check rather than cited as a pathway ω. A properly partitioned (per-family-ω)
  reanalysis is the upgrade if the concatenated number is retained.
- Parsimony (not ML/marginal) ancestral reconstruction — adequate for a 4-taxon tree
  where states are near-determined; would be upgraded to IQ-TREE marginal ASR only if
  a deeper taxon sample were added.

## Tool versions (pinned)

Python 3.12.3; numpy 2.4.6; matplotlib 3.10.9. Alignments: MAFFT (game_selection
pipeline, README 05 / game_selection). No external phylogenetics dependency (Fitch
parsimony implemented in-script).
