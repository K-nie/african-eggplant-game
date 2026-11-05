# Rate-aware coding-burden null for the macrocarpon GAME4 concentration (complete)

**Status: complete (2026-09-22).** A reviewer-driven follow-up to README
[18](18_matched_nulls.md) part 2. README 18 tested the macrocarpon-branch GAME4 coding
burden (14 substitutions) against a **protein-length** null and reported it significantly
over-burdened (expected 3.69, P ≈ 1×10⁻⁵). That null assumes every GAME/SGT family
substitutes at the same per-residue rate. This analysis relaxes that assumption and asks
whether GAME4's burden still stands once among-family **substitution-rate heterogeneity**
is accounted for.

## Question

Cytochrome P450s and glycosyltransferases do not evolve at the same tempo. A
length-proportional null therefore mis-specifies the neutral expectation for a
fast-evolving family: a gene that changes more everywhere will also change more on the
macrocarpon branch, with no selection needed. Is GAME4's macrocarpon burden of 14
substitutions a genuine concentration, or just what a fast family of that size produces
by chance?

## Method

- **Rate proxy.** Fitch-parsimony reconstruction on the fixed tree
  `(((aethiopicum,anguivi),macrocarpon),torvum)` (same reconstruction as README 13,
  script 42), counting amino-acid substitutions on **every** branch, not only the two
  domesticated tips. A family's opportunity for macrocarpon-branch substitutions under a
  constant-relative-rate null is proportional to its substitution rate, estimated from
  branches **other than** the macrocarpon terminal (so the rate estimate is independent
  of the quantity being tested).
- **Three opportunity weights** (multinomial null, T = 37 macrocarpon substitutions over
  the 9 polarised families; GAME18 dropped, no torvum outgroup; 100,000 sims, seed
  20260922; closed-form Binomial(T, p_family) upper tail alongside):
  - **M1 length** — opportunity ∝ ungapped aethiopicum protein length (reproduces
    README 18 part 2; baseline).
  - **M2 rate (all branches)** — opportunity ∝ family substitutions on all
    non-macrocarpon branches (anguivi + torvum terminals + both internals + the frozen
    aethiopicum terminal). Uses the maximum data for the rate estimate.
  - **M3 rate (shallow)** — opportunity ∝ aethiopicum + anguivi terminals + the n1→n2
    internal branch only (+0.5 pseudocount to avoid zero weights). A same-timescale
    proxy that excludes the deep, possibly saturated torvum/root branch.

## Result

Per-family background substitution load exposes the confound directly: **GAME4 carries
the highest non-macrocarpon substitution load in the pathway** (133), tied in tempo only
by GAME7 (131); every other family sits at 11–46. GAME4 is not a slow gene that suddenly
changed on one branch — it is the fastest-evolving family in the set.

| null | GAME4 expected | GAME4 P(≥14) | χ² goodness-of-fit P |
|---|---|---|---|
| M1 length (README 18) | 3.69 | ≈ 1×10⁻⁵ (binom 6.3×10⁻⁶) | 3.7×10⁻⁶ |
| **M2 rate, all branches** | **10.54** | **0.14** | 0.17 |
| **M3 rate, shallow ingroup** | **9.06** | **0.049** | 0.24 |

- Under the length null GAME4's 14 substitutions are ~4× the expectation and highly
  significant. Under a rate-aware null the expectation rises to 9–10.5, and the observed
  14 is **within chance**: P = 0.14 (all non-macrocarpon branches) or marginal P = 0.049
  (shallow ingroup only, right at the 0.05 line).
- The pathway-wide "burden more concentrated than length predicts" claim (χ² GOF P =
  3.7×10⁻⁶ under length) also dissolves once rate is modelled (P = 0.17 / 0.24).
- No other family departs from any null.

**Interpretation.** The P ≈ 1×10⁻⁵ GAME4 coding-burden signal is an artifact of the
length null ignoring rate heterogeneity. GAME4's macrocarpon coding load is not
significantly greater than expected for a family that evolves this fast. The honest
statement is that GAME4 carries the **largest raw** macrocarpon coding burden (a
descriptive fact, 14 substitutions), **not** that the burden is concentrated beyond
neutral expectation.

## Bearing on the manuscript

The manuscript (§3.8, abstract, Fig 15/16 legends, Supplementary Fig. S6B) currently
cites "14 where 3.69 are expected (P = 1×10⁻⁵)" as evidence that GAME4's coding load is a
real concentration on the CYP88B1 node "and not a size artifact." That specific
inferential claim does not survive a rate-aware null and must be reframed:

- Keep: GAME4 carries the highest **raw** macrocarpon coding burden (14 substitutions) —
  descriptive, still one of the three triangulation axes as a raw signal.
- Drop/soften: the length-null P = 1×10⁻⁵ and the "concentrated beyond what length
  predicts / not a size artifact" inference. Replace with the rate-aware result — the
  burden is within expectation for the fastest-evolving family in the pathway (P = 0.14;
  marginal 0.049 on a shallow proxy).
- The GAME4 **triangulation** (highest raw coding burden + second-highest organ F_ST +
  only nominal BUSTED hit) is unchanged as a descriptive prioritisation; only the coding
  axis's *significance* claim changes. This keeps the paper's "triangulated candidate,
  not tested convergence" framing intact and, if anything, more internally consistent
  (the paper already declines to attach a p-value to the locus overlap).

This is a headline-number change; the reframing wording awaits Benjamin's decision before
it goes into the manuscript prose.

## Reproduce

```bash
conda activate eggplant-phase1
python scripts/54_coding_burden_rate_null.py
```

## Outputs

- `results/tables/Table_P1_coding_burden_rate_null.tsv` — per-family observed burden,
  background/shallow substitution load, and expected/binomial-p/sim-p under all three
  nulls; header carries the GAME4 and overall statistics.
- `results/figures/Fig_P1_coding_burden_rate_null.{pdf,png}` — **A** observed vs expected
  burden under the three nulls (GAME4 highlighted); **B** GAME4 P(≥14) by null on a log
  axis with the 0.05 line. Panel letters bold, uppercase, 11 pt (sans-serif).

## Caveats

- **The rate proxy is itself estimated from few substitutions on 4 taxa.** M2 leans
  heavily on the deep torvum/root branch (116 of GAME4's 133 background substitutions),
  which may be partly saturated and could over-state GAME4's shallow-branch rate. M3
  guards against that by using only shallow ingroup branches and still returns P = 0.049
  — i.e. the loss of significance is robust to which rate proxy is used; the two proxies
  bracket the answer between "not significant" and "marginal," never at 1×10⁻⁵.
- **This is still a folding/coding-count argument, not a functional one.** Whether any of
  the 14 macrocarpon substitutions changes GAME4/CYP88B1 catalysis is untested (README
  14 ΔΔG is a stability proxy; no enzyme assay).
- Parsimony ancestral reconstruction on 4 taxa — adequate where states are near-determined
  (README 13 caveat), would be upgraded to marginal ASR with a deeper taxon sample.

## Tool versions (pinned)

Python 3.x (eggplant-phase1); numpy 1.26.4; scipy 1.15.2 (`binom`, `chi2`); matplotlib
3.4.3. Alignments: MAFFT single-copy protein orthologs (README 05 / game_selection).
