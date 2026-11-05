#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# DAG PRE-script for the call node: build the BAM list and chromosome list once the map
# node finishes. Because map failures are non-fatal (see map_sample.sh), the panel that
# reaches calling is "whatever mapped cleanly" -- so validate every BAM with
# `samtools quickcheck` and only list the good ones. A partial/truncated BAM left by an
# OOM-killed job must never enter the joint call.
set -euo pipefail
B=$PROJECT_DIR
ST=$HOME/.conda/envs/nordic_barley_phylo/bin/samtools
MINBAM=31   # abort if fewer than this survive -- catches a systemic break (e.g. bad index)

: > "$B/config/bam_list.txt"
good=0; bad=0
for bam in "$B"/data/bam/*.bam; do
    [ -e "$bam" ] || continue
    if "$ST" quickcheck "$bam" 2>/dev/null; then
        echo "$bam" >> "$B/config/bam_list.txt"; good=$((good+1))
    else
        echo "WARN: failed quickcheck, excluding: $bam" >&2; bad=$((bad+1))
    fi
done

if [ "$good" -lt "$MINBAM" ]; then
    echo "ERROR: only $good BAMs passed quickcheck (<$MINBAM) -- refusing to call. Check the map logs." >&2
    exit 1
fi

# All nuclear seqids (chr1-12 + contigs); drop organelles -- no NLR/control gene is
# organellar and diploid -mv calling on deep plastid/mito pileups is meaningless + slow.
cut -f1 "$B/data/genomes/Saethiopicum.fasta.fai" | grep -vxE 'chrC|chrM' > "$B/config/chroms.txt"

echo "bam_list=$good (excluded $bad) chroms=$(wc -l < $B/config/chroms.txt)"
if [ -s "$B/config/failed_samples.txt" ]; then
    echo "NOTE: $(wc -l < "$B/config/failed_samples.txt") sample(s) skipped during mapping:"
    cat "$B/config/failed_samples.txt" >&2
fi
