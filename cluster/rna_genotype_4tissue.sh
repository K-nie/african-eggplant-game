#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Independent confirmation of the atlas-plant genotype assignment: ONE run per tissue
# (leaf SRR8640119, fruit SRR8640171, flower SRR8640173, root SRR8640170) — tissue-balanced
# to cover more of the panel's expressed SNPs. Same pipeline as 148513 (full 10-run set).
set -euo pipefail
B=$PROJECT_DIR
BWA=$HOME/.conda/envs/ayb_align/bin/bwa
SAMTOOLS=$HOME/.conda/envs/nordic_barley_phylo/bin/samtools
BCFTOOLS=$HOME/.conda/envs/nordic_barley_phylo/bin/bcftools
REF=$B/data/genomes/Saethiopicum.fasta
VCF=$B/data/vcf/reseq.snps.filtered.vcf.gz
OUT=$B/rna_genotype_4tissue
mkdir -p $OUT
CPU=${OMP_NUM_THREADS:-8}
RUNS="SRR8640119 SRR8640171 SRR8640173 SRR8640170"   # leaf fruit flower root

echo "[$(date)] concatenating 4 tissue runs: $RUNS"
: > $OUT/m1.fq.gz; : > $OUT/m2.fq.gz
for s in $RUNS; do cat $B/data/rnaseq/$s/${s}_1.fastq.gz >> $OUT/m1.fq.gz; cat $B/data/rnaseq/$s/${s}_2.fastq.gz >> $OUT/m2.fq.gz; done

echo "[$(date)] bwa mem"
$BWA mem -t "$CPU" -R "@RG\tID:RNA4\tSM:RNA\tPL:ILLUMINA" "$REF" "$OUT/m1.fq.gz" "$OUT/m2.fq.gz" 2>>$OUT/bwa.err \
  | $SAMTOOLS view -q 20 -b - | $SAMTOOLS sort -@4 -o "$OUT/rna4.q20.bam" -
$SAMTOOLS index "$OUT/rna4.q20.bam"
rm -f $OUT/m1.fq.gz $OUT/m2.fq.gz

echo "[$(date)] calling genotypes at panel sites (biallelic enforced downstream; DP>=10)"
$BCFTOOLS mpileup -f "$REF" -T "$VCF" -a FORMAT/AD,FORMAT/DP --max-depth 2000 -q 20 -Q 20 "$OUT/rna4.q20.bam" 2>>$OUT/mpileup.err \
  | $BCFTOOLS call -m -Oz -o "$OUT/rna4.genotypes.vcf.gz"
$BCFTOOLS index -t "$OUT/rna4.genotypes.vcf.gz"
$BCFTOOLS view -i 'FORMAT/DP>=10' -m2 -M2 -v snps "$OUT/rna4.genotypes.vcf.gz" -Oz -o "$OUT/rna4.genotypes.dp10.vcf.gz"
$BCFTOOLS index -t "$OUT/rna4.genotypes.dp10.vcf.gz"
echo "[$(date)] DONE. dp10 biallelic sites:"; $BCFTOOLS view -H "$OUT/rna4.genotypes.dp10.vcf.gz" | wc -l
