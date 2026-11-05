#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Detached watcher: wait until the resequencing download cluster drains, confirm
# all 81 runs verified (DONE markers) and the Y11 reference is fully indexed,
# then submit the variant-calling DAG. Refuses to submit on incomplete downloads.
set -uo pipefail
B=$PROJECT_DIR
LOG=$B/logs/watch_submit.log
DLCLUSTER="${1:-142135}"
NEED=81

echo "=== watcher start $(date) (download cluster $DLCLUSTER) ===" >> "$LOG"

while true; do
    remaining=$(condor_q "$DLCLUSTER" -af ClusterId 2>/dev/null | wc -l)
    done=$(grep -l '^DONE ' "$B"/logs/dl_*.out 2>/dev/null | wc -l)
    echo "$(date) in_queue=$remaining done=$done/$NEED" >> "$LOG"
    if [ "$remaining" -eq 0 ]; then
        if [ "$done" -ge "$NEED" ]; then
            echo "$(date) downloads complete" >> "$LOG"
            break
        fi
        echo "$(date) ERROR: queue drained but only $done/$NEED verified; NOT submitting DAG" >> "$LOG"
        exit 1
    fi
    sleep 300
done

# reference must be fully indexed before mapping
for ext in fai amb ann bwt pac sa; do
    if [ ! -f "$B/data/genomes/Y11.fna.$ext" ]; then
        echo "$(date) ERROR: missing Y11.fna.$ext; NOT submitting DAG" >> "$LOG"
        exit 2
    fi
done

echo "$(date) reference indexed; submitting variants.dag" >> "$LOG"
cd "$B"
condor_submit_dag -force scripts/variants.dag >> "$LOG" 2>&1
echo "$(date) condor_submit_dag rc=$? (see scripts/variants.dag.dagman.out)" >> "$LOG"
