#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Gather per-chromosome VCFs -> concat -> biallelic-SNP filter. Thresholds are
# deliberately mild here; refine (depth, MAF, HWE) downstream per analysis.
set -euo pipefail
B=$PROJECT_DIR
BCF=$HOME/.conda/envs/nordic_barley_phylo/bin/bcftools
OUT=$B/data/vcf

ls "$OUT"/*.vcf.gz | grep -vE 'reseq\.' | sort -V > "$B/config/vcf_parts.txt"
"$BCF" concat -f "$B/config/vcf_parts.txt" -Oz -o "$OUT/reseq.raw.vcf.gz"
"$BCF" index "$OUT/reseq.raw.vcf.gz"

"$BCF" view -m2 -M2 -v snps "$OUT/reseq.raw.vcf.gz" -Ou \
    | "$BCF" filter -e 'QUAL<30 || F_MISSING>0.2' -Oz -o "$OUT/reseq.snps.filtered.vcf.gz"
"$BCF" index "$OUT/reseq.snps.filtered.vcf.gz"
"$BCF" stats "$OUT/reseq.snps.filtered.vcf.gz" > "$OUT/reseq.snps.filtered.stats.txt"
echo "DONE_MERGE_FILTER $(date)"
