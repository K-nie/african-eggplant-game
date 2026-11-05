#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Pull the resequencing panel VCF from the HTCondor submit node into the local project
# tree, so the load-metric pipeline (scripts/33_nlr_load_metric.py) has its one
# cluster-side input. Nothing here is produced locally: the DAG cluster/variants.dag
# emits data/vcf/reseq.snps.filtered.vcf.gz on the cluster, and this brings it home.
#
# Path B: the panel is mapped to the annotated Saethiopicum (Solaet3 v1.5) assembly,
# so the reference, gene models, and the NLR gene-id list already live in-repo
# (data/genomes/aethiopicum/ + config/Saethiopicum_nlr_gene_ids.txt) -- the
# assembly-space NLR calls are already in Saethiopicum coordinates. Only the VCF
# needs pulling. Idempotent: rsync transfers only what changed.
set -uo pipefail

HOST="${CLUSTER_HOST:-cluster}"                       # ~/.ssh/config Host cluster -> the HTCondor submit node
REMOTE="$PROJECT_DIR"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$HERE/results/cluster_pull/variants"
mkdir -p "$DEST"

echo "== pulling from ${HOST}:${REMOTE} -> ${DEST}"

# --- required: the filtered panel VCF, its index, and the bcftools stats ---
req=(
  "data/vcf/reseq.snps.filtered.vcf.gz"
  "data/vcf/reseq.snps.filtered.vcf.gz.csi"
  "data/vcf/reseq.snps.filtered.stats.txt"
)
fail=0
for f in "${req[@]}"; do
  echo "-- required: $f"
  if ! rsync -avz --partial "${HOST}:${REMOTE}/${f}" "$DEST/"; then
    echo "   !! MISSING on cluster (or transfer failed): $f" >&2
    fail=1
  fi
done

echo
if [ "$fail" -ne 0 ]; then
  echo "RESULT: required VCF inputs are not all present on the cluster yet."
  echo "        Check the DAG status first:  ssh ${HOST} 'condor_q; ls -la ${REMOTE}/data/vcf/'"
  exit 1
fi

echo "RESULT: VCF pulled to $DEST"
ls -la "$DEST"
echo
echo "NEXT: run the load metric (ref/GFF/NLR-id list are in-repo, already validated):"
echo "      python scripts/33_nlr_load_metric.py --sesoi 0.1"
