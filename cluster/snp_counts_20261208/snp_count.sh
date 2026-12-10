#!/bin/bash
# SNP counts for the 54-accession call set (2026-12-08). Same commands and bcftools build as the original runs
# (merge_filter.sh used $HOME/.conda/envs/nordic_barley_phylo/bin/bcftools, 1.23.1). Counts records with -H | wc -l.
set -euo pipefail
which=$1; BCF=$HOME/.conda/envs/nordic_barley_phylo/bin/bcftools; V=$HOME/projects/eggplant/data/vcf
echo "host=$(hostname) start=$(date -Is) count=$which"; $BCF --version | head -1
case $which in
  raw_biallelic)  md5sum $V/reseq.raw.vcf.gz;  n=$($BCF view -m2 -M2 -v snps -H $V/reseq.raw.vcf.gz | wc -l) ;;
  maf05_fmiss02)  md5sum $V/reseq.snps.filtered.vcf.gz; n=$($BCF view -e 'F_MISSING>0.2' -q 0.05:minor -H $V/reseq.snps.filtered.vcf.gz | wc -l) ;;
esac
echo "COUNT $which $n"; echo "end=$(date -Is)"
