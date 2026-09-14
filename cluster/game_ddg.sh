#!/bin/bash
# Paper 1 structural-consequence Stage 2: score each macrocarpon-branch substitution
# on the WT scaffold of one lead GAME enzyme with TWO independent, MSA-free,
# structure-based predictors so no single method's bias drives the call:
#   ThermoMPNN         -- stability-supervised GNN on ProteinMPNN embeddings; emits
#                         ddG in kcal/mol (ddG > 0 = destabilising). Full site-
#                         saturation run; we filter to our substitutions at merge.
#   ProteinMPNN 0-shot -- structure-conditioned log-likelihood ratio from vanilla
#                         ProteinMPNN; NOT trained on stability data (no leakage).
#                         pmpnn_destab = -(logP(mut)-logP(wt)); > 0 = disfavoured.
# A substitution called destabilising by BOTH (ThermoMPNN ddG >= 1 kcal/mol AND
# ProteinMPNN pmpnn_destab >= 2) is the confident structural-consequence call.
#
# Runs on CPU (both predictors are light at inference); no GPU requested. Reuses the
# ThermoMPNN repo's bundled weights, so no MSA database and no hhblits.
#
# Input : $B/game/ddg/fold/<FAM>/*_relaxed_rank_001*.pdb  (WT structure, Stage 1)
#         $B/game/ddg/leadenz/<FAM>.mutations.txt          (<WT><pos><MUT> per line)
# Output: $B/game/ddg/scores/<FAM>.ddg.tsv  (family, mutation, ddg_thermompnn,
#         pmpnn_destab, both_destab)
set -euo pipefail
FAM=${1:?usage: game_ddg.sh FAM}
B=/home/glbrc.org/narhmadey/projects/eggplant
TMPNN=/home/glbrc.org/narhmadey/tools/ThermoMPNN
PY=/home/glbrc.org/narhmadey/envs/ddg/bin/python

FOLD=$B/game/ddg/fold/${FAM}
MUT=$B/game/ddg/leadenz/${FAM}.mutations.txt
OUTDIR=$B/game/ddg/scores
mkdir -p "$OUTDIR"
PDB=$(ls "$FOLD"/*_relaxed_rank_001*.pdb 2>/dev/null | head -1)
[ -s "$PDB" ] || { echo "[$FAM] ERROR: no rank-001 PDB in $FOLD"; exit 1; }
[ -s "$MUT" ] || { echo "[$FAM] ERROR: missing mutation list $MUT"; exit 1; }

# --- Predictor 1: ThermoMPNN site-saturation on the WT scaffold ---
( cd "$TMPNN/analysis" && "$PY" custom_inference.py \
      --pdb "$PDB" --chain A \
      --model_path "$TMPNN/models/thermoMPNN_default.pt" \
      --out_dir "$OUTDIR" > "$OUTDIR/${FAM}.thermompnn.log" 2>&1 )
# custom_inference writes ThermoMPNN_inference_<pdbstem>.csv into OUTDIR
TMPNN_CSV=$(ls "$OUTDIR"/ThermoMPNN_inference_*.csv 2>/dev/null | \
            grep "$(basename "${PDB%.pdb}")" | head -1)
[ -z "$TMPNN_CSV" ] && TMPNN_CSV=$(ls -t "$OUTDIR"/ThermoMPNN_inference_*.csv | head -1)

# --- Predictor 2: ProteinMPNN zero-shot LLR at our substitutions ---
"$PY" "$B/scripts/proteinmpnn_zeroshot.py" \
      --repo "$TMPNN" --pdb "$PDB" --chain A \
      --mutations "$MUT" --out "$OUTDIR/${FAM}.pmpnn.tsv" \
      > "$OUTDIR/${FAM}.pmpnn.log" 2>&1

# --- Merge onto one signed table ---
"$PY" "$B/scripts/game_ddg_merge.py" \
      --family "$FAM" --mutations "$MUT" \
      --thermompnn "$TMPNN_CSV" \
      --pmpnn "$OUTDIR/${FAM}.pmpnn.tsv" \
      --out "$OUTDIR/${FAM}.ddg.tsv"

echo "[$FAM] done -> $OUTDIR/${FAM}.ddg.tsv"
