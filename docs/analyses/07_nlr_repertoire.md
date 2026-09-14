# NLR repertoire (Paper 2)

**Question.** How large is each genome's NLR immune-receptor arsenal, and how
does it break down by class (TNL / RNL / CNL-other)? This is the headline
count for the immune-expansion story and the input pool for the NB-ARC tree
(unit 08).

**Inputs.**
- Per-genome proteomes/annotations under `../../data/genomes/*`.
- NLR annotation + NB-ARC (PF00931) HMM scan from the cluster (`nlr_scan`,
  env `myconote`: hmmsearch/esl-sfetch).

**Script.** `../../scripts/10_nlr_repertoire.py`.

**Outputs.**
- `results/tables/Table4_NLR_repertoire.{tsv,xlsx}` — per-species class counts.
- `results/figures/Fig5_nlr_repertoire.{pdf,png,tiff}`.

**Caveats.**
- NLR counts are HMM-detection products and scale with annotation completeness;
  a fragmented assembly under-counts. Weigh the totals against Table1 before
  claiming a species has a "smaller" arsenal — smaller detected is not always
  smaller real.
- Class assignment (TNL/RNL/CNL-other) is domain-architecture based. Partial
  models missing the N-terminal domain default to CNL/other and can inflate that
  bin. The NB-ARC tree (08) is the check on whether class structure holds
  phylogenetically.
