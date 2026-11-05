#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Split an ENA single-file paired run (mate blocks R1.. then R2.., headers tagged
# /1 and /2) into synchronized _1/_2 fastq.gz for uniform downstream mapping.
# One streaming pass; routes each 4-line record to R1 or R2 by mate tag.
set -euo pipefail
RUN="${1:?usage: split_single.sh <run>}"
B=$PROJECT_DIR
D=$B/data/resequencing/$RUN
SRC=$D/${RUN}.fastq.gz
R1=$D/${RUN}_1.fastq.gz
R2=$D/${RUN}_2.fastq.gz

[ -f "$SRC" ] || { echo "ERROR: no $SRC" >&2; exit 2; }
if [ -f "$R1" ] && [ -f "$R2" ]; then echo "SKIP $RUN already split"; exit 0; fi

zcat "$SRC" | awk -v r1cmd="gzip -c > $R1.part" -v r2cmd="gzip -c > $R2.part" '
    NR%4==1 { if ($0 ~ /\/2$/) { m=2; b++ } else { m=1; a++ } }
    { if (m==2) print | r2cmd; else print | r1cmd }
    END { close(r1cmd); close(r2cmd); print "mate1="a" mate2="b > "/dev/stderr" }
' 2> "$D/${RUN}.split.counts"

a=$(sed -E 's/.*mate1=([0-9]+).*/\1/' "$D/${RUN}.split.counts")
b=$(sed -E 's/.*mate2=([0-9]+).*/\1/' "$D/${RUN}.split.counts")
if [ -z "$a" ] || [ "$a" != "$b" ]; then
    echo "ERROR: $RUN mate imbalance mate1=$a mate2=$b" >&2
    rm -f "$R1.part" "$R2.part"; exit 3
fi
mv "$R1.part" "$R1"; mv "$R2.part" "$R2"
echo "DONE_SPLIT $RUN pairs=$a $(date)"
