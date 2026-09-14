#!/usr/bin/env bash
# Fetch the 5-genome comparative assembly + annotation set for Phase 1.
# Accessions verified in analysis/config/data_sources.tsv. Reference: Yu et al. 2025
# (Hortic Res uhaf248) for the NCBI T2T assemblies; Benoit et al. 2025 (Nat Genet)
# for the SolGenomics pangenome bundles.
set -euo pipefail

ROOT="/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis"
GEN="$ROOT/data/genomes"
LOG="$ROOT/logs"
mkdir -p "$GEN" "$LOG"

source /Users/black_einstein/miniconda3/etc/profile.d/conda.sh
set +u                          # conda activation hooks reference unbound vars
conda activate eggplant-phase1
set -u

# --- NCBI assemblies via datasets CLI ---
fetch_ncbi () {
  local acc="$1" name="$2"
  echo ">>> [$name] $acc"
  local dst="$GEN/$name"
  mkdir -p "$dst"
  datasets download genome accession "$acc" \
    --include genome,gff3,protein \
    --filename "$dst/${acc}.zip"
  ( cd "$dst" && unzip -o "${acc}.zip" >/dev/null && rm -f "${acc}.zip" )
  echo "    done -> $dst"
}

fetch_ncbi GCA_054833515.1 aethiopicum_Y11
fetch_ncbi GCA_054833465.1 melongena_Gui5

# --- SolGenomics pangenome bundles (gzipped tar of FASTA + annotation) ---
fetch_sol () {
  local url="$1" name="$2"
  echo ">>> [$name] $url"
  local dst="$GEN/$name"
  mkdir -p "$dst"
  local f="$dst/$(basename "$url")"
  wget -q --show-progress -O "$f" "$url"
  if tar tzf "$f" >/dev/null 2>&1; then
    tar xzf "$f" -C "$dst"
  else
    gunzip -kf "$f"
  fi
  echo "    done -> $dst"
}

fetch_sol https://solgenomics.net/ftp/genomes/Solanum_pangenomics/Sanguivi.genome_annotation.gz     anguivi
fetch_sol https://solgenomics.net/ftp/genomes/Solanum_pangenomics/Smacrocarpon.genome_annotation.gz  macrocarpon
fetch_sol https://solgenomics.net/ftp/genomes/Solanum_pangenomics/Storvum.genome_annotation.gz        torvum

echo "ALL GENOME FETCHES COMPLETE"
find "$GEN" -maxdepth 2 -type f \( -iname '*.fa' -o -iname '*.fna' -o -iname '*.fasta' -o -iname '*.gff*' -o -iname '*.faa' -o -iname '*protein*' \) | sort
