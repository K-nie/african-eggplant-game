#!/usr/bin/env bash
# Step 1c: MAFFT L-INS-i -> trimAl -automated1 -> IQ-TREE 3 (ModelFinder, 1000 UFBoot, SH-aLRT 1000).
set -euo pipefail
BIN=${BIN:-$HOME/miniconda3/envs/eggplant-phase1/bin}
T=results/game17_18_orthology/1c_tree
$BIN/mafft --localpair --maxiterate 1000 --thread 4 --quiet $T/set.faa > $T/set.mafft.faa
$BIN/trimal -in $T/set.mafft.faa -out $T/set.mafft.trimal.faa -automated1
$BIN/iqtree3 -s $T/set.mafft.trimal.faa -m MFP -B 1000 -alrt 1000 -T 4 --seed 20261218 \
   -o "tomato|Solyc11g010760" --prefix $T/game17_18 -redo --quiet
