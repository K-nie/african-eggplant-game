#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# RNA-seq genotype assignment (OPTIMIZED: concatenate the 10 runs, map ONCE so the
# bwa index loads a single time). One S. aethiopicum plant pooled across tissues ->
# genotypes at the 54-accession reseq-VCF sites for cultivar-group assignment.
set -euo pipefail
B=$PROJECT_DIR
BWA=$HOME/.conda/envs/ayb_align/bin/bwa
SAMTOOLS=$HOME/.conda/envs/nordic_barley_phylo/bin/samtools
BCFTOOLS=$HOME/.conda/envs/nordic_barley_phylo/bin/bcftools
REF=$B/data/genomes/Saethiopicum.fasta
VCF=$B/data/vcf/reseq.snps.filtered.vcf.gz
OUT=$B/rna_genotype
mkdir -p $OUT
CPU=${OMP_NUM_THREADS:-8}

echo "[$(date)] concatenating 10 RNA runs"
cat $B/data/rnaseq/SRR*/SRR*_1.fastq.gz > $OUT/merged_R1.fq.gz
cat $B/data/rnaseq/SRR*/SRR*_2.fastq.gz > $OUT/merged_R2.fq.gz

echo "[$(date)] bwa mem (single index load)"
$BWA mem -t "$CPU" -R "@RG\tID:RNA\tSM:RNA\tPL:ILLUMINA" \
   "$REF" "$OUT/merged_R1.fq.gz" "$OUT/merged_R2.fq.gz" 2>>$OUT/bwa.err \
   | $SAMTOOLS view -q 20 -b - \
   | $SAMTOOLS sort -@4 -o "$OUT/rna_merged.q20.bam" -
$SAMTOOLS index "$OUT/rna_merged.q20.bam"
rm -f $OUT/merged_R1.fq.gz $OUT/merged_R2.fq.gz

echo "[$(date)] calling genotypes at reseq-VCF sites (DP>=10)"
$BCFTOOLS mpileup -f "$REF" -T "$VCF" -a FORMAT/AD,FORMAT/DP \
     --max-depth 2000 -q 20 -Q 20 "$OUT/rna_merged.q20.bam" 2>>$OUT/mpileup.err \
  | $BCFTOOLS call -m -Oz -o "$OUT/rna.genotypes.vcf.gz"
$BCFTOOLS index -t "$OUT/rna.genotypes.vcf.gz"
$BCFTOOLS view -i 'FORMAT/DP>=10' "$OUT/rna.genotypes.vcf.gz" -Oz -o "$OUT/rna.genotypes.dp10.vcf.gz"
$BCFTOOLS index -t "$OUT/rna.genotypes.dp10.vcf.gz"
echo "[$(date)] DONE. sites all / dp10:"
$BCFTOOLS view -H "$OUT/rna.genotypes.vcf.gz" | wc -l
$BCFTOOLS view -H "$OUT/rna.genotypes.dp10.vcf.gz" | wc -l
