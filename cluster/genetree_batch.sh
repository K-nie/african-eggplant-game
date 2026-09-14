#!/bin/bash
# Per-locus gene trees for a batch of single-copy orthogroups: mafft-auto align
# -> IQ-TREE (LG+G, fast) -> relabel gene-ID tips to species. Saves alignment
# (for later concatenation/sCF) and the gene tree. Tips: Sol{aet3,ang8,mac3,tor1}_ .
set -euo pipefail
BATCH="${1:?usage: genetree_batch.sh <batch_name>}"
B=/home/glbrc.org/narhmadey/projects/eggplant
MAFFT=/home/glbrc.org/narhmadey/.conda/envs/phylo_env/bin/mafft
IQ=/home/glbrc.org/narhmadey/.conda/envs/phylo_env/bin/iqtree
SEQ=$B/phylo/genetrees/seq
LIST=$B/phylo/genetrees/batches/$BATCH
ALNDIR=$B/phylo/genetrees/aln; mkdir -p "$ALNDIR"
TREEOUT=$B/phylo/genetrees/out; mkdir -p "$TREEOUT"
WORK=${_CONDOR_SCRATCH_DIR:-/tmp}/gt.$BATCH; mkdir -p "$WORK"
: > "$TREEOUT/$BATCH.treefiles"

while read og; do
    [ -s "$SEQ/$og.fa" ] || continue
    "$MAFFT" --auto --anysymbol --thread 1 "$SEQ/$og.fa" > "$ALNDIR/$og.aln" 2>/dev/null || continue
    "$IQ" -s "$ALNDIR/$og.aln" -m LG+G -fast -T 1 --prefix "$WORK/$og" -redo >/dev/null 2>&1 || continue
    sed -E -e 's/Solaet3_[^:,()]+/aethiopicum/g' -e 's/Solang8_[^:,()]+/anguivi/g' \
           -e 's/Solmac3_[^:,()]+/macrocarpon/g' -e 's/Soltor1_[^:,()]+/torvum/g' \
           "$WORK/$og.treefile" >> "$TREEOUT/$BATCH.treefiles"
done < "$LIST"
rm -rf "$WORK"
echo "DONE_GENETREES $BATCH $(date)"
