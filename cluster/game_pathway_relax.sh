#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Pathway-level concatenated selection test across the GAME/SGT families.
# For each family: pal2nal the species-named protein alignment onto its CDS to a
# codon alignment. Concatenate the per-family blocks into a 4-taxon supermatrix
# (gap-padding any family missing a species), then run HyPhy RELAX (test =
# aethiopicum+macrocarpon domesticated tips vs anguivi+torvum wild reference;
# CORRECTED 2026-10-09) and BUSTED on the supermatrix. One properly-powered pathway test, unlike the
# 3-4 taxon per-family subtree scans. No `set -e`: a single family's pal2nal
# failing must not abort the concatenation.
set -uo pipefail
B=$PROJECT_DIR
BIN=$HOME/.conda/envs/selection_env/bin
PAL=$BIN/pal2nal.pl
HYPHY=$BIN/hyphy
PY=/usr/bin/python3
CPU=${OMP_NUM_THREADS:-4}
P=$B/game/selection/_pathway

for fd in "$P"/*/; do
    fam=$(basename "$fd")
    [ -f "$fd/${fam}.pep.aln.faa" ] || continue
    "$PAL" "$fd/${fam}.pep.aln.faa" "$fd/${fam}.cds.fna" -output fasta \
        > "$fd/${fam}.codon.fasta" 2> "$fd/${fam}.pal2nal.err"
    n=$(grep -c '^>' "$fd/${fam}.codon.fasta" 2>/dev/null || echo 0)
    echo "[$fam] codon sequences=${n}"
done

"$PY" "$B/scripts/23_pathway_concat.py" "$P"
SM="$P/pathway_supermatrix.fasta"
[ -s "$SM" ] || { echo "no supermatrix built — abort"; exit 1; }

"$HYPHY" CPU="$CPU" relax --alignment "$SM" --tree "$P/species.relax.nwk" \
    --test Test --output "$P/pathway.RELAX.json" 2> "$P/pathway.RELAX.err" \
    || echo "RELAX failed"
"$HYPHY" CPU="$CPU" busted --alignment "$SM" --tree "$P/species.nwk" \
    --srv Yes --output "$P/pathway.BUSTED.json" 2> "$P/pathway.BUSTED.err" \
    || echo "BUSTED failed"
echo "[pathway] done -> $(ls $P/pathway.*.json 2>/dev/null | tr '\n' ' ')"
