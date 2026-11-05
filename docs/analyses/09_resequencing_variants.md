# Resequencing variant pipeline (complete)

**Status: complete (2026-09-10).** The panel VCF is pulled locally at
`../../results/cluster_pull/variants/reseq.snps.filtered.vcf.gz` (54 samples,
15,463,578 biallelic SNPs) and feeds the NLR load metric
([10](10_nlr_load_metric.md)).

**Question.** Within-species / within-panel variation mapped against the
annotated Saethiopicum (Solaet3 v1.5) assembly — the basis for the
frequency-based domestication signal (RQ4), complementing the
comparative-genomics (between-genome) frame. Mapping to the annotated
Saethiopicum means the VCF is directly usable with the Saethiopicum-coordinate
NLR gene ids.

**Inputs.**
- Public resequencing reads (accessions in `../../config/data_sources.tsv`).
- Saethiopicum (Solaet3 v1.5) assembly as mapping reference.

**Cluster jobs (`../../cluster/`, HTCondor).** The `variants.dag` chain:
`index_ref` → `download_reseq` → `split_single` → `map_samples` →
`merge_filter` → `call_regions`. Reads → mapped BAMs → filtered regional VCFs.

Tools and parameters per step (recorded in the cluster shell scripts):
- **map_samples** (`cluster/map_sample.sh`): fastp trim → `bwa mem` (per-run `@RG`) →
  `samtools sort`/`merge` → duplicate marking (`samtools collate → fixmate -m → sort →
  markdup`) → `samtools index`. bwa from `comparegenome_env`, samtools 1.24 from
  `nordic_barley_phylo`, fastp from `myconote`.
- **call_regions** (`cluster/call_region.sh`): joint call across all BAMs, scattered per
  chromosome, `bcftools mpileup -a AD,DP -q 20 -Q 20` (min mapping & base quality 20) →
  `bcftools call -mv` (multiallelic caller, default diploid). bcftools 1.24 (htslib 1.24).
- **merge_filter** (`cluster/merge_filter.sh`): `bcftools concat` →
  `bcftools view -m2 -M2 -v snps` (biallelic SNPs) →
  `bcftools filter -e 'QUAL<30 || F_MISSING>0.2'` (QUAL ≥ 30, call rate ≥ 80%).
- **No MAF/MAC/HWE/depth filter at panel build** — deliberately mild (see the header
  comment in `merge_filter.sh`), deferred to each downstream analysis.

**Outputs (present).**
- `../../results/cluster_pull/variants/reseq.snps.filtered.vcf.gz` (+ `.csi`,
  `.stats.txt`) — merged, filtered biallelic-SNP panel, pulled via
  `cluster/pull_variants.sh` (byte-exact rsync). 54 samples, 15,463,578 SNPs.

**Caveats.**
- Reference choice shapes the reference-bias profile; note it in any downstream
  frequency interpretation. The panel is mapped to the annotated Saethiopicum
  (Solaet3 v1.5), so the VCF is directly usable with the Saethiopicum-coordinate
  NLR gene ids.
- Panel composition: the joint call is "whatever mapped cleanly" — per-sample map
  failures are non-fatal (`cluster/map_sample.sh`) and the call node's PRE script
  (`cluster/make_lists.sh`) rebuilds the BAM list from BAMs that pass
  `samtools quickcheck`. Any skipped samples are logged in
  `config/failed_samples.txt`.

**Load pipeline (complete).**
- `cluster/pull_variants.sh` — rsync the filtered panel VCF (+ index, stats) from
  `cluster` into `results/cluster_pull/variants/`. The Saethiopicum reference, GFF,
  and NLR-id list already ship in-repo.
- `scripts/33_nlr_load_metric.py` — per-gene pi(N)/pi(S) from the panel
  (Nei-Gojobori site denominators on Saethiopicum CDS), NLR vs controls matched on
  CDS length + GC%, and the TOST equivalence core with a plain delete-one-block
  jackknife SE (blocks = NLR tandem clusters). SESOI **0.1** (anchored to the ~9%
  NLR cost of resistance, Tian et al. 2003; see [10](10_nlr_load_metric.md))
  on the natural-log ratio scale (theta = ln(rN) − ln(rC)) — equivalence means the
  NLR-vs-control pi(N)/pi(S) ratio sits within [e^-0.1, e^+0.1] = [0.905, 1.105],
  i.e. parity to within ~10%. Run and results documented in
  [10_nlr_load_metric](10_nlr_load_metric.md).
- **Remaining covariate gap:** recombination-rate and expression covariates for
  control matching are not staged (matching uses length + GC only); the block
  jackknife guards against NLR tandem-array pseudoreplication.
