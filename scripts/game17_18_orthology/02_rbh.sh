#!/usr/bin/env bash
# Step 1b: forward search of tomato GAME17/GAME18 against four eggplant-clade proteomes, then the
# best forward hit of each species searched back against ITAG4.0. DIAMOND 2.2.5 (eggplant-phase1).
set -euo pipefail
D=${DIAMOND:-$HOME/miniconda3/envs/eggplant-phase1/bin/diamond}
SK=${SEQKIT:-$HOME/miniconda3/envs/eggplant-phase1/bin/seqkit}
R=results/game17_18_orthology; P=$R/proteomes; O=$R/1b_rbh
FMT="qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"
$SK grep -p Solyc07g043480 -p Solyc07g043500 $P/tomato.faa > $O/tomato_game17_18.faa
for g in aethiopicum anguivi macrocarpon torvum; do
  $D blastp --very-sensitive -q $O/tomato_game17_18.faa -d $P/$g --max-target-seqs 25 -e 1e-5 \
     --outfmt 6 $FMT --quiet -o $O/fwd_$g.tsv
done
# best forward hit per (query, species) by bitscore; DIAMOND reports hits sorted by score within query
: > $O/best_fwd_ids.txt
for g in aethiopicum anguivi macrocarpon torvum; do
  for q in Solyc07g043480 Solyc07g043500; do awk -v q=$q '$1==q' $O/fwd_$g.tsv | head -1 | cut -f2 >> $O/best_fwd_ids.txt; done
done
sort -u $O/best_fwd_ids.txt -o $O/best_fwd_ids.txt
for g in aethiopicum anguivi macrocarpon torvum; do $SK grep -f $O/best_fwd_ids.txt $P/$g.faa; done > $O/best_fwd.faa
$D blastp --very-sensitive -q $O/best_fwd.faa -d $P/tomato --max-target-seqs 25 -e 1e-5 \
   --outfmt 6 $FMT --quiet -o $O/rev_vs_itag4.tsv
