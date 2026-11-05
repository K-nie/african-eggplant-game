#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Ortholog-clean codon selection scan for one GAME family. Loops over the
# single-copy ortholog subclades staged under game/selection/$FAM/subtrees/
# (built by scripts 20_game_subtrees.R + 21_game_subtree_seqs.py). For each:
# pal2nal codon alignment, then HyPhy BUSTED / RELAX / aBSREL. Unlike the
# whole-family run this never mixes paralogs, so dN/dS is interpretable -- at the
# cost of tiny (3-4 taxon) trees, so per-subtree power is low. No `set -e`: one
# subtree failing must not abort the rest.
set -uo pipefail
FAM=${1:?usage: game_selection_subtrees.sh FAMILY}
B=$PROJECT_DIR
BIN=$HOME/.conda/envs/selection_env/bin
PAL=$BIN/pal2nal.pl
HYPHY=$BIN/hyphy
CPU=${OMP_NUM_THREADS:-4}
SUB=$B/game/selection/$FAM/subtrees

for sd in "$SUB"/${FAM}_sub*/; do
    sid=$(basename "$sd")
    cd "$sd"
    "$PAL" "${sid}.pep.aln.faa" "${sid}.cds.fna" -output fasta > "${sid}.codon.fasta" 2> "${sid}.pal2nal.err"
    n=$(grep -c '^>' "${sid}.codon.fasta" 2>/dev/null || echo 0)
    echo "[$sid] codon sequences=${n}"
    if [ "${n:-0}" -lt 3 ]; then echo "[$sid] SKIP (<3 sequences)"; continue; fi
    "$HYPHY" CPU="$CPU" busted --alignment "${sid}.codon.fasta" --tree "${sid}.tree.nwk" \
        --srv Yes --output "${sid}.BUSTED.json" 2> "${sid}.BUSTED.err" || echo "[$sid] BUSTED failed"
    "$HYPHY" CPU="$CPU" relax --alignment "${sid}.codon.fasta" --tree "${sid}.relax.nwk" \
        --test Test --output "${sid}.RELAX.json" 2> "${sid}.RELAX.err" || echo "[$sid] RELAX failed"
    "$HYPHY" CPU="$CPU" absrel --alignment "${sid}.codon.fasta" --tree "${sid}.tree.nwk" \
        --output "${sid}.aBSREL.json" 2> "${sid}.aBSREL.err" || echo "[$sid] aBSREL failed"
    echo "[$sid] done -> $(ls ${sid}.*.json 2>/dev/null | tr '\n' ' ')"
done
echo "[$FAM] all subtrees processed"
