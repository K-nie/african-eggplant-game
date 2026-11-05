#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Codon-level selection scan for one GAME/SGT family (pilot: GAME4).
# Takes the ingroup protein alignment + gene tree already built by
# game_family_trees, back-translates it onto the focal-species CDS to get a
# codon alignment, then runs three HyPhy tests:
#   BUSTED  - gene-wide episodic diversifying selection (whole family)
#   RELAX   - is selection RELAXED or INTENSIFIED on the aeth+mac domesticated
#             tips ({Test} branches) vs the wild relatives anguivi+torvum
#             (reference)?  [CORRECTED 2026-10-09]
#   aBSREL  - which individual branches carry episodic selection
# Ingroup-only for now (tomato dropped; no local tomato CDS). Inputs are staged
# under $B/game/selection/$FAM by scripts/19_game_selection_prep.py + tree prep.
set -euo pipefail
FAM=${1:?usage: game_selection.sh FAMILY}
B=$PROJECT_DIR
BIN=$HOME/.conda/envs/selection_env/bin
PAL=$BIN/pal2nal.pl
HYPHY=$BIN/hyphy
CPU=${OMP_NUM_THREADS:-4}
WD=$B/game/selection/$FAM
cd "$WD"

# 1. back-translate protein alignment -> codon alignment
"$PAL" "${FAM}.pep.aln.faa" "${FAM}.cds.fna" -output fasta > "${FAM}.codon.fasta"
nseq=$(grep -c '^>' "${FAM}.codon.fasta" || true)
echo "[$FAM] pal2nal codon alignment: ${nseq} sequences"
[ "${nseq:-0}" -ge 4 ] || { echo "[$FAM] ERROR: <4 sequences after pal2nal"; exit 1; }

# 2. HyPhy selection tests
"$HYPHY" CPU="$CPU" busted --alignment "${FAM}.codon.fasta" --tree "${FAM}.ingroup.nwk" \
    --srv Yes --output "${FAM}.BUSTED.json"
"$HYPHY" CPU="$CPU" relax  --alignment "${FAM}.codon.fasta" --tree "${FAM}.relax.nwk" \
    --test Test --output "${FAM}.RELAX.json"
"$HYPHY" CPU="$CPU" absrel --alignment "${FAM}.codon.fasta" --tree "${FAM}.ingroup.nwk" \
    --output "${FAM}.aBSREL.json"

echo "[$FAM] done -> $(ls ${FAM}.*.json | tr '\n' ' ')"
