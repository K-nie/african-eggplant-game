#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Download one SRA run's FASTQ from ENA (direct, md5-verified) into the eggplant
# project tree. GENOMIC runs -> data/resequencing/<run>, TRANSCRIPTOMIC -> data/rnaseq/<run>.
# Idempotent: a file whose md5 already matches is skipped, so failed jobs re-run cheaply.
set -euo pipefail

RUN="${1:?usage: fetch_run.sh <run_accession>}"
BASE="$PROJECT_DIR"
TSV="$BASE/config/PRJNA523664_files.tsv"

row=$(awk -F'\t' -v r="$RUN" '$1==r{print; exit}' "$TSV")
[ -n "$row" ] || { echo "ERROR: $RUN not found in $TSV" >&2; exit 2; }

src=$(printf '%s' "$row" | cut -f2)
ftp=$(printf '%s' "$row" | cut -f4)
md5=$(printf '%s' "$row" | cut -f5)

if [ "$src" = "TRANSCRIPTOMIC" ]; then OUT="$BASE/data/rnaseq"; else OUT="$BASE/data/resequencing"; fi
DEST="$OUT/$RUN"
mkdir -p "$DEST"

IFS=';' read -ra URLS <<< "$ftp"
IFS=';' read -ra SUMS <<< "$md5"

for i in "${!URLS[@]}"; do
    path="${URLS[$i]}"
    want="${SUMS[$i]:-}"
    url="https://${path}"
    fn="$DEST/$(basename "$path")"

    if [ -f "$fn" ] && [ -n "$want" ]; then
        have=$(md5sum "$fn" | cut -d' ' -f1)
        if [ "$have" = "$want" ]; then echo "OK cached $fn"; continue; fi
    fi

    echo "GET $url"
    wget -q --tries=5 --timeout=120 --waitretry=15 -O "$fn" "$url"

    if [ -n "$want" ]; then
        have=$(md5sum "$fn" | cut -d' ' -f1)
        [ "$have" = "$want" ] || { echo "MD5 MISMATCH $fn have=$have want=$want" >&2; exit 3; }
        echo "MD5 OK $fn"
    fi
done
echo "DONE $RUN ($src)"
