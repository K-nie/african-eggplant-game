#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# RQ0 supermatrix ML species tree: ModelFinder + 1000 UFBoot + SH-aLRT on the
# OrthoFinder single-copy-ortholog concatenated alignment. Rooted on torvum (ID 3).
# OrthoFinder IDs: 0 aethiopicum, 1 anguivi, 2 macrocarpon, 3 torvum.
set -euo pipefail
B=$PROJECT_DIR
IQ=$HOME/.conda/envs/phylo_env/bin/iqtree
ALN=$B/phylo/supermatrix/SpeciesTreeAlignment.fa
OUT=$B/phylo/supermatrix
T="${OMP_NUM_THREADS:-8}"

cd "$OUT"
"$IQ" -s "$ALN" -m MFP -B 1000 -alrt 1000 -T "$T" \
    -o 3 --prefix sco_supermatrix -redo

# relabel numeric tips -> species names (tips are (X: or ,X:; branch lengths are :X so safe)
sed -e 's/\([(,]\)0:/\1aethiopicum:/g' -e 's/\([(,]\)1:/\1anguivi:/g' \
    -e 's/\([(,]\)2:/\1macrocarpon:/g' -e 's/\([(,]\)3:/\1torvum:/g' \
    sco_supermatrix.treefile > sco_supermatrix.named.treefile
echo "DONE_SUPERMATRIX $(date)"
