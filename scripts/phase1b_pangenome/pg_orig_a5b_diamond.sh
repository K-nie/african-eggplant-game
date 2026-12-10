#!/bin/bash
# A5b best-hit search, ORIGINAL command (session 2026-11-15 16:47, recovered from the run transcript; the
# scratchpad holding its outputs was deleted). DIAMOND 2.2.5 (env eggplant-phase1). Used by chains A, B and C.
# Usage: pg_orig_a5b_diamond.sh <out_dir> <analysis_root>
set -e
DM=diamond
SC="$1"; cd "$2"
$DM version
$DM makedb --in data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta -d "$SC/tomato" --quiet
for g in aethiopicum:Saethiopicum anguivi:Sanguivi macrocarpon:Smacrocarpon torvum:Storvum; do
  name=${g%%:*}; pref=${g##*:}
  $DM blastp -q data/genomes/$name/${pref}_proteins.fasta -d "$SC/tomato" \
     --max-target-seqs 5 -e 1e-5 --outfmt 6 qseqid sseqid bitscore pident length \
     -o "$SC/diamond_${name}_vs_tomato.tsv" --quiet --threads 4
  echo "$name done: $(wc -l < "$SC/diamond_${name}_vs_tomato.tsv") hits"
done
