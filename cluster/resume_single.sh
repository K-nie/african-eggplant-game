#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Resume a stalled ENA single-file download (wget -c), md5-verify against the
# manifest, then split into _1/_2. For the 2 WGA runs that stalled mid-stream.
set -euo pipefail
RUN="${1:?usage: resume_single.sh <run>}"
B=$PROJECT_DIR
D=$B/data/resequencing/$RUN
MANI=$B/config/PRJNA523664_files.tsv
mkdir -p "$D"

row=$(awk -F'\t' -v r="$RUN" '$1==r{print;exit}' "$MANI")
[ -n "$row" ] || { echo "ERROR: $RUN not in manifest" >&2; exit 2; }
ftp=$(printf '%s' "$row" | cut -f4)
md5=$(printf '%s' "$row" | cut -f5)
url="https://${ftp}"
dst="$D/${RUN}.fastq.gz"

wget -c -q --tries=10 --timeout=120 -O "$dst" "$url"
got=$(md5sum "$dst" | cut -d' ' -f1)
[ "$got" = "$md5" ] || { echo "ERROR: $RUN md5 mismatch got=$got want=$md5" >&2; exit 3; }
echo "DONE_RESUME $RUN md5ok $(date)"

exec "$B/scripts/split_single.sh" "$RUN"
