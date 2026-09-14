#!/usr/bin/env bash
# Build primary-isoform proteomes (one protein per gene) for the consistent
# SolGenomics/Benoit Mikado-annotated core set, for OrthoFinder input.
# Primary transcript is taken from the GFF primary_isoform=True tag, NOT by
# assuming the .1 suffix (primary is occasionally a later isoform). The mRNA:
# header prefix is stripped because a colon in a sequence name breaks Newick
# parsing in the downstream tree steps (GeneRax/ASTRAL).
set -euo pipefail

ROOT="/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis"
GEN="$ROOT/data/genomes"
OUT="$ROOT/data/proteomes"
LOG="$ROOT/logs"
mkdir -p "$OUT" "$LOG"

source /Users/black_einstein/miniconda3/etc/profile.d/conda.sh
set +u
conda activate eggplant-phase1
set -u

# genome_dir  gff_basename  proteome_basename  output_name
build () {
  local dir="$1" gff="$2" prot="$3" name="$4"
  local g="$GEN/$dir/$gff" p="$GEN/$dir/$prot"
  local ids="$OUT/${name}.primary_ids.txt" out="$OUT/${name}.fa"
  echo ">>> [$name]"
  grep 'primary_isoform=True' "$g" | grep -oE 'ID=mRNA:[^;]+' | sed 's/^ID=//' | sort -u > "$ids"
  seqkit grep -f "$ids" "$p" \
    | seqkit seq -i \
    | seqkit replace -p '^mRNA:' -r '' \
    > "$out"
  local nid nseq
  nid=$(wc -l < "$ids"); nseq=$(grep -c '^>' "$out")
  echo "    primary IDs: $nid   proteins written: $nseq   -> $out"
  if [ "$nid" -ne "$nseq" ]; then echo "    WARNING: id/seq mismatch for $name"; fi
}

build aethiopicum  Saethiopicum_genes.gff3   Saethiopicum_proteins.fasta   aethiopicum
build anguivi      Sanguivi_genes.gff3       Sanguivi_proteins.fasta       anguivi
build macrocarpon  Smacrocarpon_genes.gff3   Smacrocarpon_proteins.fasta   macrocarpon
build torvum       Storvum_genes.gff3        Storvum_proteins.fasta        torvum

echo "=== proteome summary ==="
for f in "$OUT"/*.fa; do printf '%-14s %s seqs\n' "$(basename "$f")" "$(grep -c '^>' "$f")"; done
