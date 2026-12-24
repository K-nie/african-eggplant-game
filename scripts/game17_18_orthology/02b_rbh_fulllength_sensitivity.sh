#!/usr/bin/env bash
# Sensitivity for 1b: reverse search against ITAG4.0 with the truncated Solyc02g065670 model (317 aa)
# replaced by the full-length UniProt model A0A3Q7EZV4 (391 aa).
set -euo pipefail
D=${DIAMOND:-$HOME/miniconda3/envs/eggplant-phase1/bin/diamond}; SK=${SEQKIT:-$HOME/miniconda3/envs/eggplant-phase1/bin/seqkit}
R=results/game17_18_orthology; O=$R/1b_rbh
{ $SK grep -v -p Solyc02g065670 $R/proteomes/tomato.faa; $SK replace -p '.*' -r 'Solyc02g065670_UniProt_A0A3Q7EZV4' results/table6_branch_subs/tomato_GAME18_A0A3Q7EZV4.faa; } > $O/tomato_fulllen065670.faa
$D makedb --in $O/tomato_fulllen065670.faa -d $O/tomato_fulllen065670 --quiet
$D blastp --very-sensitive -q $O/best_fwd.faa -d $O/tomato_fulllen065670 --max-target-seqs 25 -e 1e-5 \
  --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --quiet -o $O/rev_vs_itag4_fulllen065670.tsv
