#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Frequency-aware folded SFS at NLR vs matched-control genes (RQ4 reviewer-response).
#
# Runs scripts/39_nlr_sfs.py on the HTCondor submit node instead of the laptop:
# two streamed passes over the 4.2 GB panel VCF are CPU-bound gzip decode + parse,
# which pins one core and holds the 1.1 GB reference in RAM for many minutes. Moved
# to the cluster to free local memory. Single-threaded; one slot is enough.
#
# Inputs (all already on the cluster except the NLR-id list + the two scripts, which
# are rsynced up by the caller): the panel VCF, the Saethiopicum reference + gene
# models, and the NLR gene-id list. Paths are passed to the Python via NLR_* env
# vars (script 39 falls back to its local CFG when they are unset), because the
# cluster project layout differs from the laptop's (data/vcf, data/genomes,
# data/annotation vs the local results/cluster_pull tree).
set -euo pipefail
B=$PROJECT_DIR
PY=$HOME/.conda/envs/ML_Pipeline/bin/python   # numpy 1.23.5, scipy 1.14.1, Bio 1.83

export NLR_VCF=$B/data/vcf/reseq.snps.filtered.vcf.gz
export NLR_REF=$B/data/genomes/Saethiopicum.fasta
export NLR_GFF=$B/data/annotation/Saethiopicum_genes.gff3
export NLR_IDS=$B/config/Saethiopicum_nlr_gene_ids.txt
export NLR_OUTDIR=$B/results/nlr_load

for f in "$NLR_VCF" "$NLR_REF" "$NLR_GFF" "$NLR_IDS"; do
  [ -s "$f" ] || { echo "ERROR: missing input: $f"; exit 1; }
done
mkdir -p "$NLR_OUTDIR"

cd "$B"
echo "[nlr_sfs] host=$(hostname) python=$PY"
"$PY" -u scripts/39_nlr_sfs.py
echo "[nlr_sfs] done -> $(ls -la $NLR_OUTDIR/nlr_sfs_bins.tsv $NLR_OUTDIR/nlr_sfs_summary.json 2>/dev/null)"
