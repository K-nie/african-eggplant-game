#!/bin/bash
# Genome + tomato synteny, the recipe of the committed aeth_tomato.collinearity (session 2026-11-04 19:57 and 20:41,
# recovered from the run transcript): ALL protein isoforms of the genome with headers renamed to the gene id
# (seqkit: drop 'mRNA:' and the '.N' suffix + description), ALL ITAG4.0 proteins renamed to the base gene id,
# gff = genome chr1-12 genes + tomato chr01-12 genes, DIAMOND 2.1.24 blastp all-vs-all
# --outfmt 6 -e 1e-10 --max-target-seqs 5 --more-sensitive -p 6, MCScanX defaults (-s 5 -m 25).
# Chain C (uniform recipe): the same for anguivi, macrocarpon and torvum.
#   build : pg_synteny_allvsall.sh build <out_dir>               -> <g>.pep for the four genomes (Mac, seqkit)
#   run   : pg_synteny_allvsall.sh run <genome> <code> <out_dir> <diamond> <mcscanx>
set -euo pipefail
AN="$(cd "$(dirname "$0")/../.." && pwd)"
SEQKIT=seqkit
if [ "$1" = build ]; then
  O=$2; mkdir -p "$O"
  $SEQKIT replace -p "^(Solyc\d{2}g\d{6}).*" -r '$1' "$AN/data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta" 2>/dev/null > "$O/tom.prot.faa"
  for gp in aethiopicum:Saethiopicum anguivi:Sanguivi macrocarpon:Smacrocarpon torvum:Storvum; do
    g=${gp%%:*}; p=${gp##*:}
    $SEQKIT replace -p "^mRNA:" -r "" "$AN/data/genomes/$g/${p}_proteins.fasta" 2>/dev/null \
      | $SEQKIT replace -p "\.[0-9]+(\s.*)?$" -r "" 2>/dev/null > "$O/$g.prot.faa"
    cat "$O/$g.prot.faa" "$O/tom.prot.faa" > "$O/$g.pep"
    echo "$g: $(grep -c '>' "$O/$g.prot.faa") genome proteins + $(grep -c '>' "$O/tom.prot.faa") tomato -> $g.pep"
  done
  exit 0
fi
g=$2; code=$3; O=$4; DM=$5; MCX=$6
cd "$O"; mkdir -p "mcx_$g"; cd "mcx_$g"
"$DM" version
cp "../$g.pep" "$g.pep"; cp "$AN/results/phase1b_pangenome/_rebuild_inputs/${code}_sl.gff" "$g.gff" 2>/dev/null || cp "../${code}_sl.gff" "$g.gff"
"$DM" makedb --in "$g.pep" -d "$g" --quiet
"$DM" blastp -q "$g.pep" -d "$g" -o "$g.blast" --outfmt 6 -e 1e-10 --max-target-seqs 5 --more-sensitive --quiet -p 6
"$MCX" "$g" > mcscanx.log 2>&1
echo "$g: blast rows $(wc -l < "$g.blast"); $(grep -m1 'Number of collinear genes' "$g.collinearity")"
