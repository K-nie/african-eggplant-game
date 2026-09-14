#!/bin/bash
# RQ5 codon-level selection scan for one NLR subfamily clade.
#
# Takes the unaligned full-length protein + CDS for a clade (staged by
# scripts/35_nlr_clade_seqs.py) and runs the site-level HyPhy tests that ask
# whether diversifying selection concentrates on particular codons (the LRR
# recognition surface, once mapped in Stage C):
#   MEME   - per-site EPISODIC diversifying selection (branch-heterogeneous dN>dS)
#   FUBAR  - per-site PERVASIVE diversifying selection (Bayesian posterior)
#
# Pipeline (per clade):
#   MAFFT --auto            protein alignment
#   trimAl -automated1      trimmed protein  (-> IQ-TREE topology)
#   trimAl -backtrans       SAME columns back-translated onto CDS -> codon aln
#   IQ-TREE  MFP + UFBoot    clade tree (topology + branch lengths)
#   HyPhy MEME / FUBAR       codon alignment + tree
#
# Why trimAl -backtrans and not "trim then pal2nal": pal2nal needs each ungapped
# protein to translate exactly to its CDS, which a pre-pal2nal trim breaks. Doing
# the column selection on the protein alignment and back-translating the SAME
# columns keeps the codon alignment frame-correct. Falls back to pal2nal on the
# untrimmed alignment (the GAME-scan route) if trimAl -backtrans errors.
set -euo pipefail
CLADE=${1:?usage: nlr_selection.sh CLADE}
B=/home/glbrc.org/narhmadey/projects/eggplant
PBIN=/home/glbrc.org/narhmadey/.conda/envs/phylo_env/bin
SBIN=/home/glbrc.org/narhmadey/.conda/envs/selection_env/bin
MAFFT=$PBIN/mafft
TRIMAL=$PBIN/trimal
IQTREE=$PBIN/iqtree3
PAL=$SBIN/pal2nal.pl
HYPHY=$SBIN/hyphy
CPU=${OMP_NUM_THREADS:-4}
WD=$B/nlr/selection/$CLADE
cd "$WD"

PEP=${CLADE}.pep.faa
CDS=${CLADE}.cds.fna
[ -s "$PEP" ] && [ -s "$CDS" ] || { echo "[$CLADE] ERROR: missing input pep/cds"; exit 1; }

# 1. protein alignment
"$MAFFT" --auto --anysymbol --thread "$CPU" "$PEP" > "${CLADE}.pep.aln.faa" 2> mafft.log

# 2a. trimmed protein alignment (for the tree)
"$TRIMAL" -in "${CLADE}.pep.aln.faa" -out "${CLADE}.pep.trim.faa" \
    -automated1 2> trimal.pep.log || cp "${CLADE}.pep.aln.faa" "${CLADE}.pep.trim.faa"

# 2b. codon alignment: same -automated1 columns, back-translated onto CDS
if "$TRIMAL" -in "${CLADE}.pep.aln.faa" -backtrans "$CDS" -ignorestopcodon \
        -automated1 -out "${CLADE}.codon.fasta" 2> trimal.codon.log; then
    echo "[$CLADE] codon alignment via trimAl -backtrans"
else
    echo "[$CLADE] trimAl -backtrans failed; falling back to pal2nal (untrimmed)"
    "$PAL" "${CLADE}.pep.aln.faa" "$CDS" -output fasta > "${CLADE}.codon.fasta"
fi

nseq=$(grep -c '^>' "${CLADE}.codon.fasta" || true)
echo "[$CLADE] codon alignment: ${nseq} sequences"
[ "${nseq:-0}" -ge 4 ] || { echo "[$CLADE] ERROR: <4 sequences after codon alignment"; exit 1; }

# 3. clade tree (topology + branch lengths) from the trimmed protein alignment
mkdir -p iqtree
rm -f iqtree/*.ckp.gz 2>/dev/null || true
"$IQTREE" -s "${CLADE}.pep.trim.faa" -m MFP -B 1000 -T "$CPU" \
    -pre "iqtree/${CLADE}" -redo > iqtree.log 2>&1 || echo "[$CLADE] IQ-TREE nonzero exit"
TREE=iqtree/${CLADE}.treefile
[ -s "$TREE" ] || { echo "[$CLADE] ERROR: no treefile"; exit 1; }

# 4. site-level selection tests
"$HYPHY" CPU="$CPU" meme  --alignment "${CLADE}.codon.fasta" --tree "$TREE" \
    --output "${CLADE}.MEME.json"
"$HYPHY" CPU="$CPU" fubar --alignment "${CLADE}.codon.fasta" --tree "$TREE" \
    --output "${CLADE}.FUBAR.json"

echo "[$CLADE] done -> $(ls ${CLADE}.MEME.json ${CLADE}.FUBAR.json 2>/dev/null | tr '\n' ' ')"
