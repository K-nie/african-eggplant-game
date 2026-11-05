#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Detailed per-gene phylogenetics for the GAME/SGT steroidal-glycoalkaloid pathway.
# For each verified reference gene, pull its OrthoFinder orthogroup members across the
# four eggplant-clade proteomes, add the tomato reference protein, then build a gene
# tree under two independent ML engines so the topologies can be cross-checked:
#   MAFFT L-INS-i (accurate)  ->  trimAl -automated1  ->  IQ-TREE (ModelFinder + UFBoot
#   + SH-aLRT)  AND  RAxML-NG (LG+G4, bootstrap to autoMRE convergence).
# Rooted downstream on the tomato reference. Outputs feed the cophenetic / cophylo
# congruence comparisons (RAxML vs IQ-TREE, gene tree vs species tree).
set -euo pipefail
B=$PROJECT_DIR
BIN=$HOME/.conda/envs/phylo_env/bin
PY=$BIN/python
MAFFT=$BIN/mafft
TRIMAL=$BIN/trimal
IQTREE=$BIN/iqtree3
RAXML=$BIN/raxml-ng
OG=$B/orthology/Orthogroups.tsv
PROT=$B/game/family_all.faa
REF=$B/game/ref/game_combined.faa
OUT=$B/game/family; mkdir -p "$OUT"
T="${OMP_NUM_THREADS:-4}"

# gene -> orthogroup (primary OG from the best-hit consensus)
declare -A OGMAP=(
  [GAME1]=OG0019922 [GAME2]=OG0005623 [GAME4]=OG0000319 [GAME6]=OG0005624
  [GAME7]=OG0006618 [GAME11]=OG0009603 [GAME17]=OG0031951 [GAME18]=OG0029049
  [SGT1]=OG0000500 [SGT2]=OG0007191 [SGT3]=OG0024367
)

for gene in "${!OGMAP[@]}"; do
    og=${OGMAP[$gene]}
    gd=$OUT/$gene; mkdir -p "$gd"
    fa=$gd/${gene}.faa
    "$PY" $B/scripts/extract_og.py "$OG" "$PROT" "$REF" "$og" "$gene" "$fa"
    n=$(grep -c "^>" "$fa")
    echo "[$gene] $og n=$n"
    if [ "$n" -lt 4 ]; then
        echo "[$gene] SKIP (only $n sequences, need >=4 for a tree)"
        continue
    fi
    # 1. accurate alignment
    "$MAFFT" --localpair --maxiterate 1000 --anysymbol --thread "$T" \
        "$fa" > "$gd/${gene}.aln.faa" 2> "$gd/mafft.log"
    # 2. trim ambiguous columns
    "$TRIMAL" -in "$gd/${gene}.aln.faa" -out "$gd/${gene}.trim.faa" \
        -automated1 -htmlout "$gd/${gene}.trim.html" 2> "$gd/trimal.log" || \
        cp "$gd/${gene}.aln.faa" "$gd/${gene}.trim.faa"
    # alignment width = summed length of the first record's sequence lines
    cols=$(awk '/^>/{if(seen)exit; seen=1; next} {c+=length($0)} END{print c+0}' \
        "$gd/${gene}.trim.faa")
    echo "[$gene] aln->trim width=$cols"
    # 3a. IQ-TREE: ModelFinder + UFBoot + SH-aLRT, root on tomato ref
    rm -f "$gd"/iqtree/*.ckp.gz 2>/dev/null || true
    mkdir -p "$gd/iqtree"
    "$IQTREE" -s "$gd/${gene}.trim.faa" -m MFP -B 1000 -alrt 1000 \
        -o "REF_${gene}_Slyc" -T "$T" -pre "$gd/iqtree/${gene}" -redo \
        > "$gd/iqtree.log" 2>&1 || echo "[$gene] IQ-TREE nonzero exit"
    # 3b. RAxML-NG: LG+G4 ML search + bootstrap to autoMRE convergence
    mkdir -p "$gd/raxml"
    "$RAXML" --all --msa "$gd/${gene}.trim.faa" --model LG+G4 \
        --bs-trees autoMRE{1000} --threads "$T" --seed 42 \
        --prefix "$gd/raxml/${gene}" --force perf_threads \
        > "$gd/raxml.log" 2>&1 || echo "[$gene] RAxML-NG nonzero exit"
    echo "[$gene] DONE"
done
echo "DONE_GAME_FAMILY_TREES $(date)"
