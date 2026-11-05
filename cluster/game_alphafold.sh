#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Paper 1 structural-consequence Stage 1: fold the aethiopicum WT scaffold for one
# lead GAME enzyme (localColabFold / AlphaFold2). This WT monomer structure is the
# fixed background onto which the macrocarpon-branch substitutions are scored (ddG).
#
# ColabFold install confirmed on the HTCondor cluster (localcolabfold, 2026-09-12):
#   binary  : $HOME/localcolabfold/colabfold-conda/bin/colabfold_batch
#   MSA      : remote MMseqs2 server (api.colabfold.com) -- no local databases,
#              so the GPU exec node needs outbound HTTPS.
#   libstdc++: the conda numpy extension needs GLIBCXX_3.4.29, newer than the
#              node's /lib64/libstdc++.so.6 -- prepend the conda lib dir to
#              LD_LIBRARY_PATH (below) or numpy.fft fails to import.
#
# Input : $B/game/ddg/leadenz/<FAM>.WT.fasta  (aethiopicum WT protein; header
#         >`<FAM>_aethiopicum_WT`; produced by scripts/43_lead_enzyme_variants.py).
# Output: $B/game/ddg/fold/<FAM>/ with the top-ranked relaxed PDB + per-residue
#         pLDDT and PAE JSON. The ddG step reads the rank-001 relaxed PDB.
set -euo pipefail
FAM=${1:?usage: game_alphafold.sh FAM}
B=$PROJECT_DIR
CB=$HOME/localcolabfold/colabfold-conda
export LD_LIBRARY_PATH=$CB/lib:${LD_LIBRARY_PATH:-}
COLABFOLD=$CB/bin/colabfold_batch

IN=$B/game/ddg/leadenz/${FAM}.WT.fasta
OUT=$B/game/ddg/fold/${FAM}
mkdir -p "$OUT"
[ -s "$IN" ] || { echo "[$FAM] ERROR: missing WT FASTA $IN"; exit 1; }

# Monomer enzyme fold. --amber relaxes the top model (clean geometry for ddG);
# keep PAE for a per-domain confidence read on the substituted positions.
"$COLABFOLD" \
    --num-models 5 --num-recycle 3 --rank plddt \
    --amber --use-gpu-relax \
    "$IN" "$OUT" > "$OUT/colabfold.log" 2>&1

echo "[$FAM] done -> $(ls "$OUT"/*_relaxed_rank_001*.pdb 2>/dev/null | head -1)"
