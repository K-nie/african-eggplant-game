#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Fetch GAME/SGT reference proteins from S. lycopersicum by EXACT NCBI accession
# (eutils free-text search is unreliable for numbered gene symbols). Each accession
# was confirmed by its observed RefSeq defline. Every record is re-verified against
# an expected keyword; mismatches are dropped and logged. This seed set (confirmed
# core GAME biosynthesis + sterol glucosyltransferases) is presented for sign-off;
# GAME8/9/12/15/17/18/25/31 remain gaps pending literature accessions.
set -u
B=$PROJECT_DIR
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
OUT=$B/game/ref; mkdir -p "$OUT"
FAA=$OUT/game_refs.faa; : > "$FAA"
LOG=$OUT/game_refs_log.tsv; printf 'gene\taccession\texpect_kw\tdefline\tlength\tstatus\n' > "$LOG"

# gene | accession | expected keyword (case-insensitive) to confirm identity
MAP=(
  "GAME1|NP_001233853.2|galactosyltransferase"
  "GAME2|NP_001233860.1|metabolism 2"
  "GAME4|NP_001352903.1|metabolism 4"
  "GAME6|NP_001352908.1|metabolism 6"
  "GAME7|NP_001352907.1|metabolism 7"
  "GAME11|NP_001233775.1|dioxygenase"
  "SGT1|ATO74554.1|glucosyltransferase sgt1"
  "SGT2|ATO74555.1|glucosyltransferase sgt2"
  "SGT3|ATO74556.1|glucosyltransferase sgt3"
)

for entry in "${MAP[@]}"; do
    IFS='|' read -r gene acc kw <<< "$entry"
    fa=$(curl -s "$E/efetch.fcgi?db=protein&id=${acc}&rettype=fasta&retmode=text"); sleep 0.4
    case "$fa" in *'"error"'*|*'rate limit'*|'') echo "  $gene $acc -> FETCH_FAIL"; \
        printf '%s\t%s\t%s\t\t0\tFETCH_FAIL\n' "$gene" "$acc" "$kw" >> "$LOG"; continue;; esac
    defline=$(printf '%s\n' "$fa" | head -1 | sed 's/^>//')
    seq=$(printf '%s\n' "$fa" | tail -n +2 | tr -d '\n\r ')
    len=${#seq}
    low=$(printf '%s' "$defline" | tr '[:upper:]' '[:lower:]')
    if printf '%s' "$low" | grep -qiF "$kw"; then st=OK; else st=KW_MISMATCH; fi
    echo "  $gene $acc -> $st ($len aa) :: $defline"
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$gene" "$acc" "$kw" "$defline" "$len" "$st" >> "$LOG"
    [ "$st" = OK ] && printf '>%s|%s\n%s\n' "$gene" "$defline" "$seq" >> "$FAA"
done
echo "verified $(grep -c '^>' "$FAA") reference proteins into game_refs.faa"
echo "DONE_GAME_FETCH $(date)"
