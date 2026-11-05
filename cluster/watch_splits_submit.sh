#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Wait for the split (142155) and resume (142156) recovery jobs to drain, then
# build the map sample list from samples whose every run has paired _1/_2 fastq
# on disk, point the mapping submit at it, and launch variants.dag. Self-adjusts
# to however many samples are recoverable (64 core, up to 66 with the 2 WGA runs).
set -uo pipefail
B=$PROJECT_DIR
LOG=$B/logs/watch_splits.log
SPLIT="${1:-142155}"
RESUME="${2:-142156}"
MANI=$B/config/dna_samples.tsv
READY=$B/config/dna_sample_list.ready.txt
DEADLINE=$(( $(date +%s) + 6*3600 ))

echo "=== split/resume watcher start $(date) (split=$SPLIT resume=$RESUME) ===" >> "$LOG"

while true; do
    sq=$(condor_q "$SPLIT" -af ClusterId 2>/dev/null | wc -l)
    rq=$(condor_q "$RESUME" -af ClusterId 2>/dev/null | wc -l)
    echo "$(date) split_in_queue=$sq resume_in_queue=$rq" >> "$LOG"
    [ "$sq" -eq 0 ] && break
    [ "$(date +%s)" -ge "$DEADLINE" ] && { echo "$(date) split deadline reached; proceeding with core set" >> "$LOG"; break; }
    sleep 180
done
# give resumes a chance but do not block the whole run on them
if [ "$rq" -ne 0 ]; then
    echo "$(date) resumes still running ($rq); proceeding without the 2 WGA samples" >> "$LOG"
fi

# build ready list: sample kept iff every run has _1 and _2 present
: > "$READY"
kept=0; dropped=0
while IFS=$'\t' read -r sample alias grp sp runs; do
    [ "$sample" = "sample_accession" ] && continue
    ok=1
    IFS=',' read -ra RS <<< "$runs"
    for r in "${RS[@]}"; do
        [ -f "$B/data/resequencing/$r/${r}_1.fastq.gz" ] && [ -f "$B/data/resequencing/$r/${r}_2.fastq.gz" ] || { ok=0; break; }
    done
    if [ "$ok" -eq 1 ]; then echo "$sample" >> "$READY"; kept=$((kept+1)); else dropped=$((dropped+1)); fi
done < "$MANI"
echo "$(date) ready samples=$kept dropped=$dropped" >> "$LOG"

# reference must be fully indexed
for ext in fai amb ann bwt pac sa; do
    [ -f "$B/data/genomes/Y11.fna.$ext" ] || { echo "$(date) ERROR: missing Y11.fna.$ext" >> "$LOG"; exit 2; }
done

sed -i "s#queue sample from .*#queue sample from $READY#" "$B/scripts/map_samples.sub"
echo "$(date) submitting variants.dag on $kept samples" >> "$LOG"
cd "$B"
condor_submit_dag -force scripts/variants.dag >> "$LOG" 2>&1
echo "$(date) condor_submit_dag rc=$? (see scripts/variants.dag.dagman.out)" >> "$LOG"
