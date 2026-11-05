#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# RQ5 Stage B: fold one NLR clade representative (localColabFold / AlphaFold2).
#
# ColabFold install confirmed on the HTCondor cluster (localcolabfold, 2026-09-12):
#   binary  : $HOME/localcolabfold/colabfold-conda/bin/colabfold_batch
#   MSA      : remote MMseqs2 server (api.colabfold.com) -- no local databases,
#              so the GPU exec node needs outbound HTTPS.
#   libstdc++: the conda numpy extension needs GLIBCXX_3.4.29, newer than the
#              node's /lib64/libstdc++.so.6 -- prepend the conda lib dir to
#              LD_LIBRARY_PATH (below) or numpy.fft fails to import.
#
# Input : $B/nlr/selection/alphafold/<CLADE>.fasta  (single rep sequence,
#         chosen by scripts/37_nlr_clade_reps.py; header = species__gene).
# Output: $B/nlr/selection/alphafold/<CLADE>/  with the top-ranked PDB + the
#         per-residue pLDDT and the PAE JSON (Stage C keeps residues at
#         pLDDT >= 70 and low PAE for the LRR-surface mapping).
set -euo pipefail
CLADE=${1:?usage: nlr_alphafold.sh CLADE}
B=$PROJECT_DIR
CB=$HOME/localcolabfold/colabfold-conda
export LD_LIBRARY_PATH=$CB/lib:${LD_LIBRARY_PATH:-}
COLABFOLD=$CB/bin/colabfold_batch

AFDIR=$B/nlr/selection/alphafold
IN=$AFDIR/${CLADE}.fasta
OUT=$AFDIR/${CLADE}
mkdir -p "$OUT"
[ -s "$IN" ] || { echo "[$CLADE] ERROR: missing rep FASTA $IN"; exit 1; }

# Monomer NLR fold. --amber relaxes the top model; keep PAE for domain-confidence.
"$COLABFOLD" \
    --num-models 3 --num-recycle 3 --rank plddt \
    --amber --use-gpu-relax \
    "$IN" "$OUT" > "$OUT/colabfold.log" 2>&1

echo "[$CLADE] done -> $(ls "$OUT"/*_relaxed_rank_001*.pdb 2>/dev/null | head -1)"
