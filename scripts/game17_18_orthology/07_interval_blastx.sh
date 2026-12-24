#!/usr/bin/env bash
# Step 1d check for unannotated copies: DIAMOND blastx of the genomic interval from the GAME6 anchor to the
# Solyc07g043510 anchor (which spans the GAME17 and GAME18 positions) against tomato GAME17/GAME18.
set -euo pipefail
D=${DIAMOND:-$HOME/miniconda3/envs/eggplant-phase1/bin/diamond}; SK=${SEQKIT:-$HOME/miniconda3/envs/eggplant-phase1/bin/seqkit}
R=results/game17_18_orthology; O=$R/1d_synteny
$D makedb --in $R/1b_rbh/tomato_game17_18.faa -d $O/game17_18 --quiet
: > $O/interval_blastx.tsv; : > $O/intervals.tsv
while read sp G start_gene end_gene; do
  gff=data/genomes/$sp/${G}_genes.gff3
  read c s <<<"$(awk -F'\t' -v g=$start_gene '$3=="gene" && $9~"ID=(gene:)?"g"[;.]" {print $1, $4}' $gff)"
  read e   <<<"$(awk -F'\t' -v g=$end_gene   '$3=="gene" && $9~"ID=(gene:)?"g"[;.]" {print $5}' $gff)"
  echo -e "$sp\t$c\t$s\t$e\t$start_gene\t$end_gene" >> $O/intervals.tsv
  $SK subseq --chr $c -r $s:$e data/genomes/$sp/$G.fasta 2>/dev/null | $SK replace -p '.*' -r "${sp}_${c}_${s}_${e}" > $O/_int.fna
  $D blastx --very-sensitive -q $O/_int.fna -d $O/game17_18 -e 1e-5 --max-target-seqs 5 --max-hsps 0 \
     --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore --quiet >> $O/interval_blastx.tsv
done <<EOT
aethiopicum Saethiopicum Solaet3_07g025820 Solaet3_07g025840
anguivi Sanguivi Solang8_07g023940 Solang8_07g023960
macrocarpon Smacrocarpon Solmac3_07g016120 Solmac3_07g016140
torvum Storvum Soltor1_07g014630 Soltor1_07g014660
EOT
rm -f $O/_int.fna
