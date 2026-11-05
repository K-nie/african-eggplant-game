# Pre-registration — confirmatory in-silico tests for Paper 1 (GAME-pathway domestication)

**Status: pre-registration (analysis plan frozen BEFORE running). Author: Benjamin Narh-Madey. Date: 2026-10-13.**

This document fixes the candidate set, the primary statistic per claim, thresholds, corrections,
and decision rules **before any test is run**, converting the follow-up from a *discovery* scan
(which already failed genome-wide correction) into a *confirmatory* analysis on a pre-named set.
It records the four-reviewer consensus (statistical-genetics, phylogenomics, math-stats-referee,
brutal-critic-prelim) on which analyses are admissible at this design and which are not. Deviations
from this plan, if any, are logged with reason at analysis time.

## 0. Design facts that govern everything

- n = 21 Gilo (fruit) + 29 Shum (leaf) + 4 wild *S. anguivi*; 15,463,578 biallelic SNPs on the
  Solaet3 v1.5 reference. **No genetic/recombination map.** Genome-wide Gilo–Shum F_ST = 0.17;
  organ is the dominant PCA axis (η² PC1 0.37).
- **Effective replication** (stated up front, drives what is admissible): **3 populations** → the
  Gilo–Shum organ contrast has *zero* replication; **~3 independent divergent loci** (SGT2, GAME4,
  the chr7 block) after LD-collapse → that, not SNP count, is the multiple-testing denominator.
- **Honest ceiling (fixed):** DNA + public-RNA inference can establish *selection-consistent,
  regulatory-ANNOTATED, localised divergence*. It cannot establish *regulatory causation* — that
  needs measured differential expression and/or metabolite data (see §6). No wording stronger than
  "prioritised candidate / consistent with" is licensed.

## 1. Frozen candidate set (named a priori, from an ORTHOGONAL line)

Nominated from the coding-recurrence / phylogenetic signal and prior pathway biology — **not** from
the F_ST that the confirmatory tests will use (this breaks the circularity):

- **Fruit branch:** SGT2 (Solaet3_09g014820), GAME4/CYP88B1 (Solaet3_08g005700).
- **Leaf branch:** the chr7 linked block GAME1 / GAME2 / GAME11.
- **Confirmatory coding locus (single):** GAME4.

This list is frozen. No locus is added after seeing a result.

## 2. Per-claim primary statistic, threshold, decision rule

### Claim A — coding regime (NO new test)
- Stays at four taxa; no added power is possible for the focal branch (no substitutions to find).
- **Reported as:** "coding sequence under purifying constraint (dN/dS 0.34 domesticated / 0.39 wild,
  both < 1); no detectable shift in selective regime, power-limited at n = 4." NOT "frozen by
  domestication" and NOT "therefore regulatory."

### Claim B — selection vs structure at the fruit/leaf candidates
- **Primary statistic:** XP-nSL (Gilo vs Shum) at the frozen candidates — cross-population, so it
  cancels the shared bottleneck that inflates single-population stats; independent of F_ST, so it is
  genuine replication of the F_ST-defined candidates, not double-dipping.
- **Secondary (soft-sweep sensitivity):** H12/H2H1, reported with an explicit note that two
  domestications from one *S. anguivi* pool imply selection on standing variation, so a null is
  uninformative, not evidence of no selection; flagged as demography-confounded.
- **Calibration:** against the demographic-envelope null (§3), NOT the structure-contaminated
  genome-wide empirical tail.
- **Threshold:** candidate must exceed the **upper bound of the neutral envelope across the whole
  admissible demographic space** (not a single point null), reported as a rank.
- **Decision rule (pre-committed):**
  - Exceeds envelope across the whole space → "selection-consistent, beyond neutral drift."
  - Exceeds only the empirical tail but not the demographic envelope → **not licensed** as selection.
  - Does not exceed → **report as "not beyond neutral drift"** — an acceptable, publishable outcome,
    consistent with the already-reported matched-null emp_p 0.078 (SGT2) / 0.085 (GAME4).
- **Gates before running:** phase the VCF (statistical phasing, uniform map) and report a
  switch-error sensitivity analysis; enforce a core-allele-count floor ≥ ~10 haplotypes; LD-collapse
  to locus units.

### Claim C — GAME4 coding selection / multi-lineage recurrence
- **Confirmatory test:** GAME4 is the single pre-registered coding hypothesis (justified by the
  macrocarpon aBSREL p = 1.5×10⁻⁶ recast as a-priori, and the fruit-branch recurrence). Under
  pre-registration, **BUSTED GAME4 p = 0.012 stands on its own** and is not penalised to q = 0.125
  by the other ten loci; the other ten remain exploratory under BH.
- **On an expanded, synteny-verified ortholog set** (see gates): RELAX (test = independent
  domestication branches vs reference) + BUSTED-E with synonymous-rate variation; an a-priori
  foreground counting independent **origins** (Gilo + Shum = one, via *S. anguivi*).
- **Convergence:** ASR-polarised substitution mapping + PCOC on the a-priori branches. K = 0 at the
  focal branch already forbids site-level convergence, so the ceiling is **region-level** recurrence
  at most; a null convergence result is expected and will be reported as a legitimate finding.
- **Gates:** synteny-verified 1:1 orthology across every added taxon (GENESPACE/MCScanX + a
  P450-family gene tree placing the candidate as the ortholog + GeneRax/NOTUNG reconciliation — the
  GAME4 orthogroup is P450-paralog-inflated, and hidden paralogy is the dominant false-positive
  source); GARD intragenic-recombination screen; use the gene tree, not the species tree.

### Supporting — regulatory localisation (NOT a mechanism test)
- Functional-class enrichment of divergence in cis-regulatory-ANNOTATED vs coding classes, with a
  **matched background** (MAF/SNP-density/distance-to-gene), **LD-collapsed to locus units**, and the
  candidate set defined **out-of-partition** from the F_ST used to test. Reported only as
  "divergence concentrated in regulatory-annotated sequence," never as "regulatory mechanism."

## 3. Demographic-envelope null (the calibration backbone)
- msprime; **fit only on a putatively neutral background** (4-fold-degenerate / intergenic, far from
  genes, **candidate regions excluded**) so the null cannot absorb the signal (self-fulfilling-null
  trap). ABC or fastsimcoal2 with explicit priors + posterior-predictive checks on summary stats the
  model did not fit (LD decay, haplotype-length spectrum). PSMC from the four genomes anchors Ne.
- **Propagate parameter uncertainty:** simulate across the posterior/CI, report candidate rank
  against the *envelope* of neutral demographies, not one point estimate. Crop–wild split time and
  migration are weakly identified at n = 4 wild — flagged, and no claim rests on them.
- Used primarily for the **F_ST/PBS magnitude** null (robust to having no map). A simulated
  *haplotype*-statistic null is sensitivity-only, with a recombination-rate (ρ) sensitivity sweep.

## 4. Evidence combination
- **NOT plain Fisher** (component p-values share SNPs → correlated). Use **Brown's method** (Fisher
  corrected for the empirical covariance of the statistics) or a joint null simulated on the same
  demographic envelope. Combine only across **orthogonal** lines (haplotype length ⟂ allele-frequency
  ⟂ regulatory localisation). Report the correlation corrected for.
- **Floor for "supported":** independent haplotype replication (Claim B) + demography-calibrated
  magnitude null + pre-registered confirmatory GAME4 coding test. No single new scan crossing 0.05
  qualifies.

## 5. Analyses EXCLUDED as inadmissible at this design (with reason)
- **Substrate docking (Vina/DiffDock) into the apo, heme-free AlphaFold GAME4 model** — physically
  meaningless for catalysis; scores are not ΔG; subs are *macrocarpon*, not focal. Replaced by
  sequence-anchored SRS/I-helix/heme-motif mapping + ConSurf conservation + a positional-enrichment
  null (region-level, no affinity number).
- **ASE / eQTL** — PRJNA523664 is a single Gilo genotype; Benoit 2025 is species-level and unmatched
  to the VCF samples; no genotype×expression pairing exists. Reframed to "expression context" only
  (pathway is transcribed, fruit-biased), never a cis-variant test.
- **BayPass C2 contrast / BayeScan** — at 3 populations the organ contrast is collinear with the
  dominant structure axis, so C2 is non-identifiable (conditions away the signal); BayeScan's island
  model is violated by domestication bottlenecks. BayPass XtX retained only as a descriptive,
  POD-calibrated ranking, if at all.
- **Motif-disruption scan (FIMO/MEME)** — no null for "more disruption than expected"; kept only as
  explicitly labelled hypothesis generation, no confirmatory p-value.

## 6. What would move "candidate" → "demonstrated" (named, not run here)
A matched **domesticated-vs-wild fruit (and leaf) RNA-seq** measuring GAME4 differential expression
(ideally with the candidate cis-variant genotyped for ASE), and/or a per-accession **LC-MS
steroidal-glycoalkaloid panel (fruit vs leaf)**. Either supplies the measured endpoint the regulatory
claim currently lacks and outweighs the entire computational plan. Recorded as the required next step.

## 7. Documentation
Each test, when run, gets its own analysis README per the standing rule: inputs + data versions,
exact commands/parameters/thresholds, the pre-registered decision rule applied, phasing/ρ settings,
the neutral-subset definition used for the demographic fit, orthology-QC evidence, and tool versions.

## 8. Deviation record — Claim C re-anchored after a paralogy discovery (2026-11-03)

Logged per §0 ("Deviations from this plan, if any, are logged with reason at analysis time")
and §7. This is a **documented deviation, not a silent replacement**: both the pre-registered
result and the corrected result are retained and reported, with the reason for re-anchoring.

**Pre-registered state.** Claim C named **GAME4 = Solaet3_08g005700** (chr8) as the single
confirmatory coding locus (§1, §2 Claim C). Under the pre-registration the confirmatory
statistic was **BUSTED GAME4 p = 0.012**, standing on its own (not penalised to q = 0.125 by
the other ten loci). A supporting a-priori justification cited an aBSREL hit on a
*S. macrocarpon* branch at **p = 1.5×10⁻⁶**.

**Reason for re-anchoring.** The pre-registration itself named the hazard: "the GAME4
orthogroup is P450-paralog-inflated, and hidden paralogy is the dominant false-positive
source" (§2 Claim C gates). That gate was then triggered. The three-axis identity resolution
in [README 26](26_game4_identity.md) — ML gene tree + chr12-synteny + genome-mapped
expression — showed the annotated chr8 anchor *Solaet3_08g005700* is a **silent, transposed
paralog** (tomato-chr8-syntenic, 0 reads in every tissue, carrying a misleading
`Solyc12g006460.2` best-hit tag), while the true tomato-chr12-syntenic, fruit-expressed GAME4
is the **chr10** copy *Solaet3_10g021600*. Both carried the same tomato tag, which is how the
wrong copy was anchored. *S. torvum* has no chr10-type copy, so corrected GAME4 is a
three-ingroup-taxon family (aeth, anguivi, macrocarpon).

**Corrected result** (HyPhy 2.5.101, `eggplant-phase1`; [README 21](21_game_selection_scan.md)
for commands and the stale→corrected table):

| test | pre-registered (chr8 + torvum, 4-taxon) | corrected (chr10 ortholog, 3-taxon) |
|---|---|---|
| BUSTED (confirmatory) | p = 0.012 | **p = 0.174** (null) |
| RELAX | p = 0.145, k = 2.82 | p = 0.520, k = 0.56 |
| aBSREL "GAME4" macrocarpon | p = 1.5×10⁻⁶ | **void** — that hit is on the chr6 paralog clade (`GAME4_sub01` = chr6, *Solmac3_06g018450*), not GAME4; the true GAME4 clade (sub03 = chr10) has no aBSREL positive (all corrected-p ≥ 0.41) |

**Interpretation of the deviation.** The confirmatory coding signal and its a-priori
justification were **both paralogy false positives** — exactly the failure mode this
pre-registration flagged. On the correctly anchored chr10 GAME4 there is no coding-level
selection by any test. The result is reported as a **null confirmatory outcome on the
re-anchored locus**, with the pre-registered chr8 result and the reason for re-anchoring
stated alongside it. A 4-taxon sensitivity analysis using tomato (Solyc12g006460) + potato
GAME4 as the outgroup (in place of the absent torvum) is reported separately; its longer
outgroup branches mean it is a sensitivity check, not the main result. No manuscript prose
was drafted on this deviation pending Benjamin's framing decision; the regulatory /
fruit-expression reading is **not** adopted by default, since matched domesticated-vs-wild
fruit differentiation at the chr10 locus has not yet been measured (§6 remains the required
next step).

**GARD not run (2026-11-03).** The Claim C intragenic-recombination gate (§2) was **not triggered**: it existed only to rule out recombination as a driver of the GAME4 coding-selection signal, and after re-anchoring to the true chr10 ortholog **no coding signal remains** (BUSTED p = 0.17, RELAX p = 0.52, aBSREL null). With nothing left to defend, the recombination screen is moot and is not run.
