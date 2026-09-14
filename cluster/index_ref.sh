#!/bin/bash
# Index the Saethiopicum (Solaet3 v1.5) reference for read mapping (samtools faidx + bwa index).
set -euo pipefail
B=/home/glbrc.org/narhmadey/projects/eggplant
ST=/home/glbrc.org/narhmadey/.conda/envs/nordic_barley_phylo/bin/samtools
BWA=/home/glbrc.org/narhmadey/.conda/envs/comparegenome_env/bin/bwa
FA=$B/data/genomes/Saethiopicum.fasta
echo "faidx $(date)"; "$ST" faidx "$FA"
echo "bwa index $(date)"; "$BWA" index "$FA"
echo "DONE_INDEX $(date)"
