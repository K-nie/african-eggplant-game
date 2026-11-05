# Tajima's D per site class + cultivated-only πN/πS sensitivity (RQ4 reviewer response)

**Status: complete (2026-10-01).** Two reviewer-response analyses that stress-test
the RQ4 "diversity-under-selection" result of README [10](10_nlr_load_metric.md).
Both reuse the canonical load machinery in `scripts/33_nlr_load_metric.py` so every
number here is directly comparable to the published load metric. The driver is
`scripts/40_tajima_structure.py`.

The published claim being tested: the NLR complement carries ~45% higher within-panel
πN/πS than length/GC-matched controls, with synonymous diversity (πS) itself ~73%
higher. README 10 reads the πS co-elevation as the signature of **deep allelic
genealogies from long-term balancing / diversifying selection**, and explicitly
rejects a **deleterious-load / recent-expansion** reading on the grounds that the NLR
folded SFS shows no rare-nonsynonymous pile-up (README 10, "SFS test"). Two gaps
remained: (1) that balancing-vs-load distinction was asserted from a folded SFS but
never reduced to a single test statistic; (2) the πN/πS contrast was computed on a
panel that pools 4 wild *S. anguivi* and 50 cultivated *S. aethiopicum*, so it could
in principle be a between-species structure artefact.

---

## Analysis 1 — Tajima's D per site class (all 54 samples)

### Question
Under a balancing / old-genealogy model, variants accumulate at intermediate
frequency, so Tajima's D is shifted **positive** (deficit of rare alleles). Under a
deleterious-load / recent-expansion model, variants are predominantly rare, so D is
**negative** (excess rare alleles). Because the πS offset in README 10 appeared at
synonymous (near-neutral) sites too, the balancing reading predicts a positive shift
visible at NLR **synonymous** sites, not only nonsynonymous. We compute D separately
for four pools: NLR-N, NLR-S, control-N, control-S (controls = the same k=5, seed=0
matched set as the published metric).

### Method
- Site classification is identical to module 33: reference CDS from the GFF3, strand
  handling via `revcomp`, Nei–Gojobori codon context via `classify_snp` → 'N' / 'S'.
- Per-site allele count `ac` and called-chromosome count `nc` are recomputed over the
  chosen sample set from **per-sample genotypes** (module 33's `parse_vcf_sites`
  collapses to all-54 counts, which cannot be subset; `scripts/40` carries a
  genotype-aware reader `parse_vcf_genotypes` that yields per-sample GT, then counts
  0/1 alleles over the kept columns, skipping `./.`). The reader was validated by
  rebuilding the all-54 load table and reproducing the published aggregate exactly
  (rN=0.7448, rC=0.5152, θ=+0.3685; see below).

### Variable-n Tajima's D convention (the key decision)
Missing genotypes make `nc` vary site to site, and a variable-n SFS has **no single
canonical Tajima's D**. The convention used here (also documented in the script
docstring) is:

- **π (mean pairwise differences)** is summed exactly per site using that site's own
  `nc`: `k_site = 2·ac·(nc−ac) / (nc·(nc−1))`; π = Σ k_site over segregating sites.
  This is exact and needs no fixed n.
- **θ_W (Watterson)** is summed exactly per site using that site's own `nc`:
  θ_W = Σ 1/a_{nc_site}, with a_m = Σ_{i=1..m−1} 1/i. Standard per-site Watterson
  correction, also exact under variable n.
- The **Tajima's D variance** `sqrt(e1·S + e2·S·(S−1))` has no exact variable-n form,
  so its constants (a1, a2, b1, b2, c1, c2, e1, e2) are formed at a single
  **effective sample size n_eff = round(mean nc over the class's retained sites)**.
  Mean (not harmonic mean) because the variance constants are smooth and near-linear
  in n across the narrow nc range seen here (mean nc ≈ 103–106 across classes), and
  the rounded integer keeps a_{n_eff} well defined. D = (π − θ_W) / sqrt(variance).
- **Sites with nc < 4 are dropped** (D undefined / unstable at tiny n). Dropped counts
  are reported per class (33–91 sites per class, all small relative to S).

n_eff is reported per class so the variance choice is fully auditable. π and θ_W are
exact regardless of n_eff; only the variance denominator depends on the convention,
and with mean nc ≈ 104 it is effectively a large-n limit.

### Results (all 54 samples)

Reproduction check (same VCF pass, all 54): NLR πN/πS = **0.7448**, control = **0.5152**,
θ = **+0.3685** — matches the published `nlr_load_summary.json` to 4 dp, confirming the
genotype-aware reader agrees with module 33.

| set | class | S | Tajima's D | π (total) | θ_W (total) | n_eff | sites dropped (nc<4) |
|---|---|---|---|---|---|---|---|
| NLR | N | 13,862 | **+0.0166** | 2673.97 | 2661.00 | 103 | 33 |
| NLR | S | 5,048 | **−0.0031** | 967.84 | 968.71 | 104 | 12 |
| control | N | 24,101 | **+0.2359** | 4925.22 | 4605.95 | 106 | 91 |
| control | S | 12,546 | **+0.3538** | 2645.28 | 2396.00 | 106 | 35 |

### Honest read
The prediction stated two things; the data split them:

1. **Load / recent-expansion is ruled out.** No pool is negative. A deleterious-load
   or recent-expansion signature would drive NLR D (especially NLR-N) negative; it is
   essentially zero (+0.017). This is consistent with, and strengthens, the SFS result
   in README 10 (no rare-nonsynonymous pile-up). On this axis the Tajima's D test
   **supports** the manuscript's rejection of the load interpretation.

2. **But the specific "NLR D more positive than control" balancing prediction is
   inverted.** NLR D sits ~0 at both N (+0.017) and S (−0.003), while the matched
   genomic-background controls are clearly **positive** (N +0.236, S +0.354). So NLRs
   are *less* positive than background, not more. The genome-wide positive D in this
   54-sample panel is the expected demographic / population-structure signal (a
   deficit of rare alleles that pushes background D up); NLRs sit *at* the neutral-
   equilibrium SFS shape (π ≈ θ_W) while the background is shifted positive.

   The clean way to state this for the manuscript: the NLR site-frequency spectrum is
   close to neutral-equilibrium (D ≈ 0 at both site classes), which **excludes the
   rare-variant excess that deleterious load requires**, but it does **not** provide
   positive evidence of balancing selection by the across-partition D contrast —
   because NLR D is not elevated above the genomic background. The πN/πS elevation is
   therefore better defended as "not load" (SFS shape + D ≈ 0) than as "balancing"
   (which the D contrast does not corroborate). This is a real nuance the reviewer
   flagged and it should be stated plainly rather than overclaimed.

---

## Analysis 2 — cultivated-only πN/πS sensitivity (n = 50)

### Question
Does the ~45%-higher-πN/πS result survive dropping the 4 wild *S. anguivi*
accessions, i.e. is it a within-*S. aethiopicum* signal or a between-species
structure artefact?

### Method
Rebuild the per-gene load table from genotypes restricted to the 50 cultivated
samples (gilo ∪ shum, from `config/reseq_sample_groups.tsv`), then run module 33's
exact aggregate / block-jackknife / TOST (SESOI = 0.10, k = 5, seed = 0). Controls
are re-matched on the cultivated-only finite-ratio pool, exactly as module 33 derives
its controls on the full panel. Allele counts are recomputed over the 50 cultivated
columns via the genotype-aware reader.

### Results

| quantity | all 54 (published) | cultivated-only (n=50) |
|---|---|---|
| NLR πN/πS (rN) | 0.7448 | **0.7464** |
| control πN/πS (rC) | 0.5152 | **0.5146** |
| θ = ln(rN) − ln(rC) | +0.3685 | **+0.3720** |
| jackknife SE | 0.0384 | **0.0381** |
| 90% CI | [0.305, 0.432] | **[0.309, 0.435]** |
| TOST p (SESOI ±0.10) | ~1 → NOT equivalent | **~1 → NOT equivalent** |
| NLR πN / control πN | 2.5× | **2.50×** |
| NLR πS / control πS (the "73%" claim) | 1.73× | **1.72×** |

### Honest read
The signal **holds** — it does not weaken and does not disappear when the wild
accessions are dropped. θ moves from +0.3685 to +0.3720 (a 0.9% change, well inside
one jackknife SE), the πN elevation stays at 2.5×, and the headline πS elevation
stays at 1.72× (vs the published 1.73× / "73% higher"). The TOST still rejects
equivalence in the same direction (load elevated, not escaped). The diversity-under-
selection result is therefore a within-cultivated-*S. aethiopicum* signal, not an
artefact of pooling the wild outgroup.

---

## Inputs (versions / provenance)
- VCF: `results/cluster_pull/variants/reseq.snps.filtered.vcf.gz` — 54 BioSample
  samples, biallelic SNPs, QUAL≥30, call-rate≥80% (see README
  [09](09_resequencing_variants.md)). 15,463,578 biallelic SNPs scanned; 55,728
  coding SNPs fell in NLR or control genes.
- Reference: `data/genomes/aethiopicum/Saethiopicum.fasta` (Solaet3 v1.5).
- Gene models: `data/genomes/aethiopicum/Saethiopicum_genes.gff3` (38,872 genes with
  usable CDS).
- NLR gene-id list: `config/Saethiopicum_nlr_gene_ids.txt` (384 ids; 384 present in
  the load table, 343 matched to controls, 1,715 control genes — identical to the
  published metric).
- Sample→group map: `config/reseq_sample_groups.tsv` — anguivi 4 (wild), gilo 21 +
  shum 29 = 50 (cultivated). All 54 VCF sample ids map; none unmapped.

## Exact command
```
cd <repo>
python scripts/40_tajima_structure.py --sesoi 0.10 -k 5 --seed 0
```
Runtime ≈ 24 min (three sequential pure-Python passes over the 4.2 GB gzip VCF:
all-54 load table for control matching, A1 Tajima pass, A2 cultivated pass). Console
log saved to `results/nlr_load/run_40_tajima_structure.log`.

## Outputs
- `results/nlr_load/nlr_tajima.json` — four D values with S, π, θ_W, n_eff, mean nc,
  dropped-site counts, plus the all-54 πN/πS reproduction and the interpretation note.
- `results/nlr_load/nlr_tajima.tsv` — the same four-row table, tab-separated.
- `results/nlr_load/nlr_cultivated_only_load.json` — cultivated-only rN, rC, πN, πS,
  the two ratios, θ, jackknife SE, 90% CI, TOST decision, and the all-54 comparison.

## Tool versions (pinned, as actually run 2026-10-01)
- python 3.12.3
- numpy 2.4.6
- scipy 1.17.1 (`scipy.stats.norm` for the TOST, via module 33)
- biopython 1.81 (`Bio.Seq.translate` for the codon table, via module 33)

## Key decisions / caveats
- **Variable-n Tajima's D convention:** π and θ_W exact per-site; variance constants
  at n_eff = round(mean nc) per class; nc<4 dropped. See the boxed section above —
  this is the one non-canonical choice and it is stated so a reviewer can audit it.
  With mean nc ≈ 104 the variance is effectively at its large-n limit, so the
  mean-vs-harmonic-mean choice for n_eff moves D negligibly.
- **Folded, not polarised:** no outgroup is used to polarise alleles, so `ac` is the
  count of the VCF ALT allele, which is not necessarily derived. Tajima's D does not
  require polarisation (it compares π to θ_W, both allele-identity-symmetric), so this
  is fine; but the four D values are **not** directly comparable to Fay & Wu's H or
  any derived-allele statistic.
- **Controls reproduce the published set exactly** (343 matched NLRs, 1,715 controls),
  so the Tajima and sensitivity numbers are on the same footing as README 10.
- **Interpretation guardrail:** positive D = deficit of rare alleles / intermediate-
  frequency excess; negative D = excess rare alleles. The honest read above follows
  that sign convention — in particular the NLR D ≈ 0 result is reported as "excludes
  load" and NOT overstated as "demonstrates balancing selection."
