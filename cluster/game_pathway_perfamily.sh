#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Per-family selection battery across the 10 GAME/SGT pathway families -- the
# statistically defensible companion to the concatenated test. Reuses the codon
# alignments already staged under game/selection/_pathway/<FAM>/ (built by the
# pathway job). For each family we run RELAX (test = aethiopicum+macrocarpon
# domesticated tips vs anguivi+torvum wild reference) and BUSTED on a
# per-family species tree pruned to the taxa actually present (GAME18 has no
# torvum ortholog, and GAME4 CORRECTED 2026-11-02 drops torvum because its only
# OG0000319 copy is the chr8 transposed paralog, not the true chr10 GAME4 ortholog
# -> both run on a 3-taxon tree; see docs/analyses/26). Reporting each family separately, rather than
# one concatenate, surfaces among-family heterogeneity instead of hiding it, and
# lets a single family (or the long torvum branch) not silently drive a pathway
# p-value. No `set -e`: one family failing must not abort the rest.
set -uo pipefail
B=$PROJECT_DIR
BIN=$HOME/.conda/envs/selection_env/bin
HYPHY=$BIN/hyphy
CPU=${OMP_NUM_THREADS:-4}
P=$B/game/selection/_pathway

for fd in "$P"/*/; do
    fam=$(basename "$fd")
    cf="$fd/${fam}.codon.fasta"
    [ -s "$cf" ] || { echo "[$fam] SKIP (no codon fasta)"; continue; }
    # CORRECTED 2026-10-09: domestication contrast = two independent domesticates
    # (aethiopicum, macrocarpon) {Test} vs wild relatives (anguivi, torvum) reference.
    if grep -q '^>torvum' "$cf"; then
        tree="((aethiopicum,anguivi),macrocarpon,torvum)"
        relax="((aethiopicum{Test},anguivi),macrocarpon{Test},torvum)"
    else
        tree="((aethiopicum,anguivi),macrocarpon)"
        relax="((aethiopicum{Test},anguivi),macrocarpon{Test})"
    fi
    echo "$tree;"  > "$fd/${fam}.tree.nwk"
    echo "$relax;" > "$fd/${fam}.relax.nwk"
    "$HYPHY" CPU="$CPU" relax --alignment "$cf" --tree "$fd/${fam}.relax.nwk" \
        --test Test --output "$fd/${fam}.RELAX.json" 2> "$fd/${fam}.RELAX.err" \
        || echo "[$fam] RELAX failed"
    "$HYPHY" CPU="$CPU" busted --alignment "$cf" --tree "$fd/${fam}.tree.nwk" \
        --srv Yes --output "$fd/${fam}.BUSTED.json" 2> "$fd/${fam}.BUSTED.err" \
        || echo "[$fam] BUSTED failed"
    echo "[$fam] done -> $(ls ${fd}/${fam}.RELAX.json ${fd}/${fam}.BUSTED.json 2>/dev/null | tr '\n' ' ')"
done
echo "[per-family] all families processed"
