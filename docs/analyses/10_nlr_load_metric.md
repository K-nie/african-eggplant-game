# NLR deleterious-load metric + TOST equivalence (RQ4)

**Status: complete (2026-09-10; SESOI citation resolved 2026-09-11).** Panel VCF
pulled, metric run, estimator corrected after statistical validation. The phantom
"Bourne et al. 2025" SESOI citation is replaced by the verified cost-of-resistance
anchor Tian et al. 2003 (see the SESOI-provenance note below); one plan
reconciliation + one scale-transfer sentence remain for Methods.

**Question (RQ4).** Did the NLR immune-receptor arsenal escape the cost of
domestication? Operationalised as a two-one-sided-test (TOST) for *equivalence*
between the NLR deleterious load and the load of matched control genes, where
load is within-panel πN/πS (nonsynonymous over synonymous nucleotide diversity).
Equivalence would mean NLRs paid no extra cost; rejecting it in the positive
direction means NLRs carry elevated nonsynonymous diversity — the
relaxed-purifying / diversifying-selection signature (dovetails RQ5, LRR
surface).

**Inputs.**
- `../../results/cluster_pull/variants/reseq.snps.filtered.vcf.gz` — panel VCF
  from the resequencing pipeline ([09](09_resequencing_variants.md)): 54 samples,
  15,463,578 biallelic SNPs, mapped to Saethiopicum (Solaet3 v1.5). Pulled via
  `cluster/pull_variants.sh` (byte-exact rsync).
- `../../data/genomes/aethiopicum/Saethiopicum.fasta` — mapping reference / CDS
  source for Nei-Gojobori site denominators.
- `../../data/genomes/aethiopicum/Saethiopicum_genes.gff3` — gene models.
- `../../config/Saethiopicum_nlr_gene_ids.txt` — 384 NLR gene ids (assembly-space
  NLR calls are already in Saethiopicum coordinates, so no coordinate transfer).

**Script.** `../../scripts/33_nlr_load_metric.py`

**Command.**
```
python scripts/33_nlr_load_metric.py --sesoi 0.1
```
`--sesoi` is required; the script refuses to invent an equivalence margin.

**Method.**
- Per-site diversity: Nei's unbiased π = n/(n−1)·2p(1−p) per biallelic SNP.
- Each SNP classified N vs S by codon context on the reference CDS (standard
  table); site denominators from Nei-Gojobori (NG86) codon counting.
- Per-gene πN = Σπ(N)/N_sites, πS = Σπ(S)/S_sites.
- **Aggregation is ratio-of-sums**, not a mean of per-gene ratios:
  rN = (Σ πN_num / Σ N_sites) / (Σ πS_num / Σ S_sites) over the NLR complement,
  rC likewise over controls. θ = ln(rN) − ln(rC).
- Control matching: each NLR matched to k=5 non-NLR genes, nearest-neighbour on
  standardized (CDS length, GC%), sampled without replacement, seed 0.
  Recombination and expression covariates are not staged (length + GC only).
- SE: **plain (unweighted) delete-one-block jackknife** (Tukey/Efron). Blocks are
  NLR tandem clusters (chain NLRs whose ranked-gene gap ≤ `MAX_INTERVENING=8`,
  matching script 31). Deleting a block removes its NLRs **and their matched
  controls jointly**, so rN and rC are resampled together.
- TOST: θ tested against ±SESOI on the natural-log ratio scale.

**Result (SESOI ±0.10).**
- genes scored 38,872 | NLR in load 384 | NLR matched 343 | controls 1,715 |
  jackknife blocks 172
- aggregate πN/πS: NLR **0.7448**, control **0.5152** (NLR ~45% higher)
- θ = ln(NLR/ctrl) = **+0.3685** (SE **0.0384**) — θ/SE ≈ 9.6
- 90% CI **[+0.3053, +0.4318]**
- TOST p = **1 → NOT equivalent**. The CI floor (+0.305) sits ~3× above the
  +0.10 bound; equivalence is decisively rejected.
- **Sensitivity (πS=0 genes):** 41 NLRs carry no synonymous polymorphism
  (per-gene ratio undefined) and are folded into the ratio-of-sums aggregate.
  Excluding them: NLR πN/πS = 0.7421, θ = +0.3648 — a −0.0037 shift, negligible.

_(Canonical, reproducible values — 2026-09-16 determinism fix; see the note
following this block. They supersede the control-side figures 0.5203 / +0.3587 /
SE 0.0376 / CI [+0.2969, +0.4206] that appear in the 2026-09-10 record below.)_

**Interpretation.** NLRs carry ~45% higher πN/πS than length/GC-matched control
genes; equivalence is rejected in the positive direction. The immune arsenal did
**not** escape the cost of domestication — it shows the classic NLR
relaxed-purifying / diversifying signature, consistent with RQ5.

**Reproducibility fix — deterministic control matching (2026-09-16).** When the
metric was extended to persist its outputs and feed Figure 2, re-runs disagreed on
the *control* side while the NLR side was byte-stable (control πN/πS observed at
0.5203, 0.5178, 0.5189 across runs). Cause: `match_controls()` picks k nearest
controls per NLR *without replacement*, so the control set depends on the order NLRs
claim neighbours — and that order came from iterating a Python `set` of gene IDs,
whose order varies with the interpreter string-hash seed between runs. The
documented `--seed 0` did not govern this (the seeded RNG was never used in the
matcher). Fix: iterate `sorted(nlr_ids)` and break `argsort` ties stably; the unused
RNG was removed. The estimator (Nei–Gojobori sites, Nei unbiased π, ratio-of-sums,
jackknife, TOST) is untouched — only the control-visit order is now pinned. Verified
deterministic: `PYTHONHASHSEED=random` and `PYTHONHASHSEED=12345` yield byte-identical
`results/nlr_load/nlr_load_summary.json`. The canonical values in the Result block
above are from this fixed, reproducible run and replace the earlier non-reproducible
control-side draw; the conclusion (θ ≫ +0.10, TOST p = 1, NOT equivalent) is unchanged.

**Key decisions / estimator corrections (2026-09-10, after statistical-genetics
validation).** The first run used a Busing-weighted block jackknife and an
`isfinite()` filter that dropped πS=0 NLRs. Three fixes applied:
1. **SE — Busing weighting → plain unweighted jackknife.** The Busing weights
   scaled by NLR-block size while each deletion also removed ~k·mⱼ controls,
   mis-specifying the scaling and making the SE anticonservative (0.0323). The
   unweighted delete-one estimator is the honest one here: SE widened to 0.0376
   (~+16%). The point estimate and decision are unchanged (θ/SE ≈ 9.5).
2. **Aggregate — include all 384 NLRs.** Ratio-of-sums pools numerators and site
   denominators, so a gene with πS=0 still contributes its sites correctly and
   must not be dropped. The old filter excluded 41 such NLRs and biased θ upward
   by ~0.004; those genes are now included and reported as the sensitivity check
   above.
3. **Population alignment.** Headline rN and the tested θ now describe the same
   384-NLR complement (previously the headline used all-in-load while θ used the
   finite-ratio subset).

**Pre-registration deviation (must be disclosed in Methods).** The Paper 2 plan
(`docs/paper2_research_plan.md` §15) pre-registered a *weighted* block jackknife
(Busing 1999 / Patterson 2012). This analysis deviates to the *plain unweighted*
delete-one-block jackknife (fix 1 above), because the Busing weights (scaled by
NLR-block size mⱼ) mis-specify the deletion mass — each block deletion also
removes ~k·mⱼ matched controls from θ's denominator, so the actual perturbation
is not captured by mⱼ. The unweighted estimator is the conservative, honest
choice and yields the *larger* SE. Statistical-genetics confirmed this deviation
is correct (confirmation pass, 2026-09-10). Record it as a planned-vs-executed
deviation with this rationale.

**SESOI provenance — RESOLVED to Tian et al. 2003 (was a phantom "Bourne et al.
2025").** The ±0.10 margin was originally attributed throughout the plan, script,
and this README to "Bourne et al. 2025" as a pre-registered cost-of-resistance
bound. That citation does not exist: no title/journal/DOI appears anywhere in the
repo and repeated web searches (2026-09-10/-11) surfaced no such paper. It is
replaced by the canonical, verified cost-of-resistance anchor: **Tian, Traw, Chen,
Kreitman & Bergelson, "Fitness costs of R-gene-mediated resistance in *Arabidopsis
thaliana*," Nature 423(6935):74–77 (2003)** — the isogenic-line study documenting
a **~9% seed-set fitness cost** of carrying the RPM1 NB-LRR even without the
pathogen. A ~9% cost is the canonical order-of-magnitude for the burden an NLR
imposes, so the ±0.10 (≈10%) equivalence margin is set to that scale. The script
(`33_nlr_load_metric.py`) and README ([09](09_resequencing_variants.md)) now cite
Tian 2003.

**Two disclosures this substitution requires in Methods.** (a) *Provenance:* frame
±0.10 as *motivated by* Tian 2003's ~9% cost — not as pre-registered from it (the
pre-registration in `docs/paper2_research_plan.*` still names the phantom Bourne
paper; **Benjamin must reconcile the plan** — either correct the pre-registered
citation or disclose the SESOI source as a planned-vs-executed deviation like the
jackknife one above). (b) *Scale transfer:* Tian's ~9% is a **fitness** cost, not a
πN/πS margin; transferring it to a ~10% bound on the polymorphism ratio needs one
justifying sentence (the load metric is the molecular footprint expected to
accompany a cost of that order).

The non-equivalence **decision is invariant** to both disclosures: the 90% CI
floor (+0.297) exceeds any cost-of-resistance equivalence margin plausibly on
this scale (it clears any SESOI up to ~0.297; it does not strictly clear 0.30 —
+0.297 < 0.30 — but no candidate margin sits that high). The distinction is moot
for the actual conclusion anyway: the positive CI independently supports "higher
load," so we are not resting a positive claim on the equivalence test. So the
citation swap and the scale transfer gate the Methods wording, not the
reject/accept call.

**Caveats** (verified by statistical-genetics confirmation pass, 2026-09-10).
- Control matching uses CDS length + GC only; recombination and expression are
  hooks, not yet supplied. NLRs sit in low-recombination tandem arrays, so the
  block jackknife (not the matching) is what guards against pseudoreplication.
- **Control linkage.** Controls are deleted jointly with their matched NLRs (so
  θ's numerator and denominator resample together), but the jackknife blocks
  partition NLRs by linkage, not controls — a control's own genomic linkage is
  not blocked. Second-order with 1,715 genome-wide controls; disclosed, not
  re-engineered. A two-way (NLR-block × control-locus) cluster-robust SE would be
  overkill for an aggregate ratio-of-sums at this block count.
- **πS=0 NLRs are sampling zeros.** The 41 folded-in NLRs have synonymous *sites*
  (S_sites > 0) but no synonymous *polymorphism* segregating in this panel — a
  sampling zero, not a structural one. Ratio-of-sums correctly pools their sites
  (borrowing strength across genes, the justification for aggregate-level rather
  than per-gene inference); sensitivity shift is +0.0037.
- πN/πS from within-panel polymorphism is a load proxy, not dN/dS divergence;
  keep the SESOI scale-transfer disclosure (Tian 2003 fitness cost → ratio margin)
  in mind when citing the equivalence bound.
- **Why the SE misestimation cannot manufacture the conclusion:** the binding
  one-sided test rejects equivalence (declines to claim escape), the conservative
  direction. An anticonservative SE would make equivalence *more* likely to be
  wrongly declared; reporting non-equivalence is self-protecting against SE error.
  172 blocks + the log transform make the normal-approx TOST sound.

**Tool versions (pinned).** python 3.12.3, numpy 2.4.6, scipy 1.17.1,
biopython 1.81. Self-test: `python scripts/33_nlr_load_metric.py --selftest`
(synthetic mock, no external data).
