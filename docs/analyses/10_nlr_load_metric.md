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

## πN vs πS decomposition (2026-09-24, reviewer-response)

Computed directly from the persisted `results/nlr_load/nlr_load_per_gene.tsv`
(ratio-of-sums over each gene class; reproduces the canonical
`nlr_load_summary.json` aggregate exactly: NLR πN/πS 0.7448, control 0.5152). The
elevation is decomposed into its two site classes:

| quantity | NLR | control | NLR/control |
| --- | --- | --- | --- |
| πN | 0.003013 | 0.001203 | 2.505× |
| πS | 0.004045 | 0.002334 | 1.733× |
| πN/πS | 0.7448 | 0.5152 | 1.446× |

**Reading.** Nonsynonymous diversity is elevated more than synonymous (2.5× vs
1.7×), so the *ratio* is genuinely higher — the headline stands. But synonymous
(near-neutral) diversity is itself **73% higher** at NLRs. That matters for three
reviewer points:

- **Adaptive vs relaxed-constraint load.** Pure relaxed purifying constraint on
  redundant copies would inflate πN while leaving πS near background. The large πS
  elevation is instead the signature of *deep allelic genealogies* — long-term
  balancing / diversifying selection (an arms race maintains anciently diverged
  alleles, inflating diversity at both site classes). This favours the
  diversifying-selection reading over a "domestication accumulated load" reading.
- **Reference-mapping / paralog collapse.** Collapsing multi-copy tandem NLRs onto
  one reference locus would also inflate within-locus diversity at *both* site
  classes — a live alternative for part of the πS (and πN) elevation. Mitigation:
  collapse inflates the numerator and denominator of each π and largely cancels in
  the πN/πS *ratio*, so the ratio (0.7448 vs 0.5152) is more robust to collapse
  than the absolute π values. This is the argument to make; it does not fully
  exclude paralog collapse, which needs callable-fraction / paralog-aware
  genotyping (BAMs not held locally).
- **Cost-of-domestication frame.** Because the expansion predates domestication
  (RQ1/Result 1) and πS is co-elevated, the elevation is better read as
  deep-genealogy / architecture than as a domestication-induced load — supports
  softening the "did not escape the cost of domestication" thesis.

Command (reproduces the table):
`python3` over `results/nlr_load/nlr_load_per_gene.tsv`, ratio-of-sums per
`gene_class` on `piN_num`/`N_sites` and `piS_num`/`S_sites`.

## Folded site-frequency spectrum (SFS) (2026-09-24, reviewer-response)

**Question.** A raised πN/πS is consistent with two opposite processes that the
aggregate ratio cannot separate: (a) *deleterious load* — relaxed purifying
selection lets weakly-deleterious nonsynonymous variants drift up, leaving an
**excess of rare** derived alleles at N sites; or (b) *balancing / diversifying
selection* — long-lived recognition-surface diversity leaves an **excess of
intermediate-frequency** N alleles. These leave opposite signatures in the folded
SFS. This analysis measures that signature directly.

**Method.** `scripts/39_nlr_sfs.py` imports the load module (`scripts/33_...`) and
rebuilds the **identical** NLR complement and matched controls (compute_gene_load →
match_controls; same reference/GFF/NLR-id list, k=5, seed=0 → 384 NLR, 1,715
controls, confirming set identity with `nlr_load_summary.json`). A second pass over
the panel VCF bins every coding SNP falling in an NLR or matched control by
**minor-allele frequency** (folded — no outgroup), keeping N and S sites separate.
MAF is a proportion `min(ac, n−ac)/n_called` (not a raw count) so per-site
missing-data variation across the 54-accession panel does not distort bins. 55,557
coding SNPs binned. Ran on the HTCondor cluster (job 144555, `cluster/nlr_sfs.{sh,sub}`,
env `ML_Pipeline`) rather than locally — two streamed passes over the 4.2 GB VCF
are single-core gzip-decode-bound and hold the 1.1 GB reference in RAM.

Folded SFS (fraction of that class's SNPs per MAF bin):

| class · site | [0,0.05) | [0.05,0.10) | [0.10,0.20) | [0.20,0.30) | [0.30,0.40) | [0.40,0.50] | n |
| --- | --- | --- | --- | --- | --- | --- | --- |
| NLR · N | 0.350 | 0.219 | 0.212 | 0.105 | 0.067 | 0.047 | 13,862 |
| NLR · S | 0.353 | 0.219 | 0.213 | 0.103 | 0.069 | 0.044 | 5,048 |
| control · N | 0.360 | 0.187 | 0.183 | 0.122 | 0.081 | 0.067 | 24,101 |
| control · S | 0.346 | 0.180 | 0.190 | 0.123 | 0.083 | 0.078 | 12,546 |

Rare (MAF<0.05): NLR·N 0.350, NLR·S 0.353, ctrl·N 0.360, ctrl·S 0.346.
Common (MAF≥0.20): NLR·N 0.219, NLR·S 0.215, ctrl·N 0.270, ctrl·S 0.283.

**Reading.**
- **The load signature is absent.** A deleterious-load reading predicts an *excess
  of rare nonsynonymous variants* at NLRs. There is none: the NLR nonsynonymous
  rare fraction (0.350) matches its own synonymous baseline (0.353) and is if
  anything *below* the matched-control nonsynonymous fraction (0.360). No
  rare-variant pile-up specific to protein-changing sites.
- **The NLR–control difference is site-class-blind, so genealogical not selective.**
  The NLR spectrum departs from controls (enriched at MAF 0.05–0.20, depleted at
  MAF ≥ 0.20) — but the *synonymous* spectrum is shifted in exact parallel
  (χ² on N-site shape = 192.7, dof 5, p = 1.0×10⁻³⁹; χ² on **S-site** shape = 122.4,
  dof 5, p = 9.6×10⁻²⁵). A difference that hits synonymous and nonsynonymous sites
  equally is a property of the shared genealogy of NLR regions — consistent with
  their 73% higher synonymous diversity (decomposition above) — not amino-acid
  selection.
- **Within-region N-vs-S.** Controls show the usual weak purifying skew (N slightly
  more rare-shifted than S: common fraction 0.270 vs 0.283); at NLRs N and S are
  indistinguishable (0.219 vs 0.215). NLRs therefore carry *no* excess of rare
  nonsynonymous variants relative to their own synonymous baseline.

**Bottom line.** The SFS does not support a deleterious-load interpretation of the
elevated NLR πN/πS — the rare-N pile-up that load requires is absent. It is
consistent with the deep-genealogy / architecture reading (co-elevated πS; expansion
predating domestication) but does **not** by itself demonstrate classic balancing
selection (there is no N-*specific* intermediate-frequency excess), so the manuscript
should not claim balancing selection from the SFS alone.

**Caveats.** Folded spectrum (no outgroup to polarise ancestral/derived), so this
sees frequency *shape*, not directional (derived-allele) skew. Same 384/1,715
length/GC-matched sets and the same paralog-collapse caveat as the load metric carry
over. Outputs: `results/nlr_load/nlr_sfs_bins.tsv`, `results/nlr_load/nlr_sfs_summary.json`.
The bins TSV ships as Supplementary Data S7
(`results/supplementary/paper2/SupplementaryData_S7_nlr_sfs_bins.tsv`); the two spectra
are rendered as Supplementary Figure S2 by `scripts/51_fig_nlr_sfs.py` →
`results/figures/FigS2_nlr_sfs.{pdf,png,tiff}` (reads `nlr_sfs_summary.json`, recomputes
nothing).

Command: `python scripts/39_nlr_sfs.py` (local, uses script-33 CFG) or the cluster
wrapper `cluster/nlr_sfs.sh` (sets `NLR_VCF/REF/GFF/IDS/OUTDIR` for the cluster paths);
then `python scripts/51_fig_nlr_sfs.py` for the figure.

**Tool versions (pinned).** Local decomposition: python 3.12.3, numpy 2.4.6,
scipy 1.17.1, biopython 1.81. SFS on the HTCondor cluster (`ML_Pipeline` env): python 3.x,
numpy 1.23.5, scipy 1.14.1, biopython 1.83. Self-test:
`python scripts/33_nlr_load_metric.py --selftest` (synthetic mock, no external data).
