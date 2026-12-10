#!/bin/bash
# A5 H3 gene FST (pg_a5_h3_fst.py) against the cluster copy of the resequencing VCF (md5-identical to the
# local results/cluster_pull copy; read in place, not transferred). Mirrors the repo layout the script expects.
set -euo pipefail
E=$HOME/.conda/envs/eggplant_offload; VCF=$HOME/projects/eggplant/data/vcf/reseq.snps.filtered.vcf.gz
echo "host=$(hostname) start=$(date -Is)"; $E/bin/bcftools --version | head -1; echo "vcf md5 $(md5sum $VCF | cut -d' ' -f1)"
echo "cpu_model=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ //') avx2=$(grep -qw avx2 /proc/cpuinfo && echo yes || echo no)"
md5sum pg_a5_h3_fst.py Saethiopicum_genes.gff3 Table_A5_label_audit.tsv _groups_2col_fullpanel.tsv
R=a; mkdir -p $R/scripts/phase1b_pangenome $R/data/genomes/aethiopicum $R/results/phase1b_pangenome $R/results/cluster_pull/variants
cp pg_a5_h3_fst.py $R/scripts/phase1b_pangenome/; cp Saethiopicum_genes.gff3 $R/data/genomes/aethiopicum/
cp Table_A5_label_audit.tsv $R/results/phase1b_pangenome/; ln -s $VCF $R/results/cluster_pull/variants/reseq.snps.filtered.vcf.gz
BCFTOOLS=$E/bin/bcftools $E/bin/python $R/scripts/phase1b_pangenome/pg_a5_h3_fst.py $PWD/_groups_2col_fullpanel.tsv
cp $R/results/phase1b_pangenome/{Table_A5_label_audit.tsv,a5_h3_fst.json,a5_h3_pergene_fst.tsv} .
echo "end=$(date -Is)"
