#!/usr/bin/env bash
# Step 2: per family MAFFT L-INS-i -> trimAl -automated1 -> IQ-TREE 3 (ModelFinder, 1000 UFBoot, 1000 SH-aLRT),
# rooted on the outgroup chosen in step 1. Same settings as results/game17_18_orthology/1c_tree.
set -uo pipefail
BIN=${BIN:-$HOME/miniconda3/envs/eggplant-phase1/bin}
R=results/pathway_ortholog_audit
run() { d=$R/$1; og=$(cat $d/outgroup.txt)
  $BIN/mafft --localpair --maxiterate 1000 --thread 2 --quiet $d/set.faa > $d/set.mafft.faa
  $BIN/trimal -in $d/set.mafft.faa -out $d/set.mafft.trimal.faa -automated1
  $BIN/iqtree3 -s $d/set.mafft.trimal.faa -m MFP -B 1000 -alrt 1000 -T 2 --seed 20261223 -o "tomato|$og" --prefix $d/tree -redo --quiet
  echo "$1 done"; }
export -f run; export R BIN
printf "%s\n" ${FAMS:-GAME1 GAME2 GAME4 GAME6 GAME7 GAME11 SGT1 SGT2 SGT3 GAME9 GAME17 GAME18} | xargs -P 4 -I{} bash -c 'run {}'
