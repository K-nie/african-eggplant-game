#!/bin/bash
# NLR NB-ARC backbone phylogeny across the four eggplant-clade genomes.
# The NB-ARC domain (PF00931) is the one conserved module every NLR carries, so a
# tree over the NB-ARC domain alone is the standard way to see lineage-specific
# expansions and shared clades across the whole immune-receptor repertoire.
#   best NB-ARC domain per NLR (lowest i-Evalue) -> esl-sfetch envelope extraction
#   -> MAFFT --auto -> trimAl -gappyout -> IQ-TREE (LG+F+R4, UFBoot 1000 + SH-aLRT).
# Tips are named <species>__<gene> so downstream colouring by species/class is trivial.
set -euo pipefail
B=/home/glbrc.org/narhmadey/projects/eggplant
PBIN=/home/glbrc.org/narhmadey/.conda/envs/phylo_env/bin
EBIN=/home/glbrc.org/narhmadey/.conda/envs/myconote/bin
MAFFT=$PBIN/mafft
TRIMAL=$PBIN/trimal
IQTREE=$PBIN/iqtree3
SFETCH=$EBIN/esl-sfetch
PROT=$B/orthology/proteomes
DOMT=$B/nlr/out
OUT=$B/nlr/tree; mkdir -p "$OUT"
T="${OMP_NUM_THREADS:-8}"

: > "$OUT/nlr_nbarc.faa"
for sp in aethiopicum anguivi macrocarpon torvum; do
    fa=$PROT/${sp}.fa
    [ -f "${fa}.ssi" ] || "$SFETCH" --index "$fa"
    # best (lowest i-Evalue) NB-ARC domain envelope per target protein
    awk -v sp="$sp" '!/^#/ {
        t=$1; iev=$13+0; ef=$20; et=$21;
        if (!(t in seen) || iev < bev[t]) { seen[t]=1; bev[t]=iev; bef[t]=ef; bet[t]=et }
    }
    END { for (t in seen) printf "%s__%s %s %s %s\n", sp, t, bef[t], bet[t], t }' \
        "$DOMT/${sp}.NB-ARC.domtbl" > "$OUT/${sp}.coords"
    "$SFETCH" -Cf "$fa" "$OUT/${sp}.coords" >> "$OUT/nlr_nbarc.faa"
    echo "[$sp] $(wc -l < "$OUT/${sp}.coords") NB-ARC domains extracted"
done
N=$(grep -c "^>" "$OUT/nlr_nbarc.faa")
echo "total NB-ARC sequences: $N"

# tip metadata (tip -> species, gene, class) for figure colouring
awk 'BEGIN{FS=OFS="\t"} NR>1{print $1"__"$2, $1, $2, $3}' "$DOMT/nlr_genes.tsv" \
    > "$OUT/nlr_tip_meta.tsv"

"$MAFFT" --thread "$T" --auto "$OUT/nlr_nbarc.faa" > "$OUT/nlr_nbarc.aln"
"$TRIMAL" -in "$OUT/nlr_nbarc.aln" -out "$OUT/nlr_nbarc.trim.aln" -gappyout
echo "alignment: $(grep -c '^>' "$OUT/nlr_nbarc.trim.aln") seqs after trimAl"

cd "$OUT"
"$IQTREE" -s nlr_nbarc.trim.aln -m LG+F+R4 -B 1000 -alrt 1000 \
    -T AUTO --threads-max "$T" --prefix nlr_nbarc -redo
echo "DONE_NLR_TREE $(date)"
