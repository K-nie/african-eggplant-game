# NLR deleterious-load outputs + Figure 2 (RQ4)

Persisted outputs of the within-panel πN/πS load metric and the TOST equivalence
test (RQ4 — "did the expanded NLR arsenal escape the cost of domestication?"). The
full method, rationale, and reproducibility record live in
`docs/analyses/10_nlr_load_metric.md`; this README documents the persisted tables
in this directory and the Figure 2 render built from them.

## What produced these files

`scripts/33_nlr_load_metric.py` was extended (2026-09-15) to persist its per-gene
table and aggregate/TOST summary; previously it only printed the aggregate to
stdout. Nothing in the statistic changed — the estimator, matching, jackknife, and
TOST are exactly as validated in README 10. The `--outdir` flag (default
`results/nlr_load`) turns on the write.

### Command (canonical run)

```
python scripts/33_nlr_load_metric.py --sesoi 0.1 --outdir results/nlr_load
```

- `--sesoi 0.1` — equivalence bound on log(πN/πS), ±0.10, anchored to the ~9%
  seed-set fitness cost of an *Arabidopsis* NB-LRR (Tian et al. 2003, Nature
  423:74–77). This is a required argument; the script refuses to invent a margin.
- `-k 5` (default) — controls per NLR, nearest-neighbour on standardized CDS length
  and GC%, sampled without replacement, `--seed 0`.

### Inputs (all in-repo / pulled)

- `results/cluster_pull/variants/reseq.snps.filtered.vcf.gz` — 54-accession,
  biallelic-SNP panel mapped to the annotated *S. aethiopicum* Solaet3 v1.5
  reference (15,463,578 SNPs).
- `data/genomes/aethiopicum/Saethiopicum.fasta` — reference.
- `data/genomes/aethiopicum/Saethiopicum_genes.gff3` — gene models.
- `config/Saethiopicum_nlr_gene_ids.txt` — which genes are NLRs.

## Outputs in this directory

- `nlr_load_per_gene.tsv` — one row per scored gene: `gene`, `gene_class`
  (NLR / control / other), `matched_to` (for controls, the NLR[s] they match),
  per-gene `piN`, `piS`, `ratio`, Nei–Gojobori `N_sites` / `S_sites`, the diversity
  numerators `piN_num` / `piS_num`, `length`, `gc`, `chrom`, `start`, and `mism`
  (SNPs discarded on reference-codon mismatch).
- `nlr_load_summary.json` — aggregate ratio-of-sums `rN` (NLR) and `rC` (control),
  `theta = ln(rN) − ln(rC)`, delete-one-block jackknife `se` and block count, 90%
  CI, TOST `tost_p` (and one-sided `p_lower` / `p_upper`), `sesoi`, `equivalent`
  flag, gene/NLR/control counts, and the no-synonymous-polymorphism sensitivity
  (`n_nlr_no_syn`, `rN_finite`, `theta_finite`).

## Confirmed aggregate result

Values below are read directly from `nlr_load_summary.json` (canonical run
2026-09-16, after the determinism fix described in the next section). Two runs
under different `PYTHONHASHSEED` values now produce byte-identical output.

| quantity | value |
| --- | --- |
| NLR πN/πS (`rN`) | 0.7448 |
| control πN/πS (`rC`) | 0.5152 |
| θ = ln(rN) − ln(rC) | +0.3685 |
| jackknife SE | 0.0384 |
| 90% CI | [+0.3053, +0.4318] |
| TOST p | 1 → **NOT equivalent** (load elevated) |
| excess load | +45% (rN/rC − 1) |
| NLR / matched / controls / blocks | 384 / 343 / 1,715 / 172 |
| sensitivity (drop 41 no-syn NLR) | NLR πN/πS 0.7421, θ +0.3648 |

**These supersede the earlier draft numbers (control 0.5203, θ +0.3587, SE 0.0376,
CI [+0.2969,+0.4206]).** Those came from a run whose control set was not
reproducible (see below); they were one draw of a non-deterministic matcher, not a
lockable value. The manuscript and `docs/analyses/10_nlr_load_metric.md` must be
updated to the reproducible values above. The scientific conclusion is unchanged:
the NLR complement carries a large, significant excess of nonsynonymous diversity
and the ±0.10 equivalence test is rejected (θ clears the bound by >0.20 log units).

## Reproducibility fix (2026-09-16): deterministic control matching

`match_controls()` in `scripts/33_nlr_load_metric.py` selects k nearest-neighbour
controls per NLR *without replacement*, so the control set depends on the order in
which NLRs claim their neighbours. That order was previously taken from iteration
over a Python `set` of NLR gene IDs, which varies with the string hash seed between
interpreter runs — so `rN` (NLR side) was stable but `rC` (control side) drifted
run-to-run (observed control πN/πS: 0.5203, 0.5178, 0.5189 across three runs). The
documented `--seed 0` did **not** control this: the RNG object it seeded was never
used inside the matcher.

Fix: iterate `sorted(nlr_ids)` (fixed claim order, hash-seed independent) and use a
stable `np.argsort(..., kind="stable")` for distance ties; the unused RNG was
removed. The estimator itself (Nei–Gojobori sites, Nei unbiased π, ratio-of-sums
aggregate, jackknife, TOST) is unchanged — only the control-visit order is now
pinned. Verified deterministic: `PYTHONHASHSEED=random` and `PYTHONHASHSEED=12345`
produce byte-identical `nlr_load_summary.json`.

## Figure 2

`scripts/50_fig_nlr_load.py` reads the two files above and renders
`results/figures/Fig2_nlr_load.{pdf,png,tiff}` — three panels: (A) arsenal-wide
aggregate πN/πS, NLR vs matched controls, with the percent excess; (B) θ with its
90% jackknife CI drawn against the ±0.10 TOST equivalence band; (C) the per-gene
πN/πS distribution, NLR vs control (finite-ratio genes; extreme ratios clipped for
display only).

```
python scripts/50_fig_nlr_load.py
```

## Tool versions

python 3.12.3, numpy 2.4.6, scipy 1.17.1, biopython 1.81, matplotlib 3.10.9.
