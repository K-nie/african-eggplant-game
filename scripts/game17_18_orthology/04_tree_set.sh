#!/usr/bin/env bash
# Step 1c input set. Tips are named <species>|<gene>.
set -euo pipefail
SK=${SEQKIT:-$HOME/miniconda3/envs/eggplant-phase1/bin/seqkit}
R=results/game17_18_orthology; P=$R/proteomes; T=$R/1c_tree; B=$R/1b_rbh
# tomato: named GAME genes + Solyc07g043450 + Solyc02g065670 (ITAG4.0 model)
printf "%s\n" Solyc07g043490 Solyc07g043410 Solyc07g043480 Solyc07g043500 Solyc07g043450 Solyc02g065670 > $T/ids_tomato_requested.txt
# added (deviation, see README): the top-5 tomato reverse hits of every best forward hit, so that the
# tomato paralogs that out-score GAME17/GAME18 on the way back are in the tree
awk '!s[$1 FS $2]++' $B/rev_vs_itag4.tsv | awk '{n[$1]++; if(n[$1]<=5) print $2}' | sort -u > $T/ids_tomato_reverse_top5.txt
echo Solyc11g010760 > $T/ids_outgroup.txt
# round 2 (see README): tomato genes collinear with any eggplant tip + 1a top-5 paralogs, from 04b_collinear_partners.py
ADD=/dev/null; [ -s $T/ids_tomato_added_partners.tsv ] && { awk 'NR>1 && $3=="yes"{print $1}' $T/ids_tomato_added_partners.tsv > $T/_add.txt; ADD=$T/_add.txt; }
cat $T/ids_tomato_requested.txt $T/ids_tomato_reverse_top5.txt $T/ids_outgroup.txt $ADD | sort -u > $T/ids_tomato_all.txt
rm -f $T/_add.txt
$SK grep -f $T/ids_tomato_all.txt $P/tomato.faa | $SK replace -p '^(\S+).*' -r 'tomato|$1' > $T/set.faa
# full-length UniProt model of Solyc02g065670 (391 aa) as an extra tip
$SK replace -p '.*' -r 'tomato|Solyc02g065670_UniProt_A0A3Q7EZV4' results/table6_branch_subs/tomato_GAME18_A0A3Q7EZV4.faa >> $T/set.faa
# eggplant clade: orthogroup members + top 10 forward hits per query per species
OG=data/orthofinder_out/Results_Aug19/Orthogroups/Orthogroups.tsv
grep -E "^(OG0031951|OG0029049)\b" $OG | cut -f2- | tr '\t,' '\n\n' | sed 's/ //g; s/\.[0-9]*$//' | grep . > $T/ids_orthogroups.txt
for g in aethiopicum anguivi macrocarpon torvum; do
  awk '!s[$1 FS $2]++' $B/fwd_$g.tsv | awk '{n[$1]++; if(n[$1]<=10) print $2}' > $T/ids_top10_$g.txt
  cat $T/ids_top10_$g.txt $T/ids_orthogroups.txt | sort -u > $T/_ids.txt
  $SK grep -f $T/_ids.txt $P/$g.faa | $SK replace -p '^(\S+).*' -r "$g|\$1" >> $T/set.faa
done
rm $T/_ids.txt
$SK fx2tab -n -l $T/set.faa | sort > $T/set_lengths.tsv
