#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Joint-call variants on one chromosome across all sample BAMs (scatter step).
set -euo pipefail
CHROM="${1:?usage: call_region.sh <chrom>}"
B=$PROJECT_DIR
BCF=$HOME/.conda/envs/nordic_barley_phylo/bin/bcftools
REF=$B/data/genomes/Saethiopicum.fasta
BL=$B/config/bam_list.txt
OUT=$B/data/vcf; mkdir -p "$OUT"

"$BCF" mpileup -f "$REF" -r "$CHROM" -b "$BL" -a AD,DP -q 20 -Q 20 -Ou \
    | "$BCF" call -mv -Oz -o "$OUT/${CHROM}.vcf.gz"
"$BCF" index "$OUT/${CHROM}.vcf.gz"
echo "DONE_CALL $CHROM $(date)"
