#!/bin/bash
# Pfam-A domain scan for the full-length criterion (doc 46): hmmsearch --cut_ga, HMMER 3.4, Pfam-A 53,275 models
# (md5-checked against the local copy; read in place from the shared filesystem). One job per protein chunk.
set -euo pipefail
c=$1; H=$HOME/.conda/envs/hmmer34; P=$HOME/projects/eggplant/offload_20261207/pfam/Pfam-A.hmm
echo "host=$(hostname) start=$(date -Is) chunk=$c"; $H/bin/hmmsearch -h | sed -n 2p; md5sum $c.faa
if [ "$c" = game4_copies ]; then
  $H/bin/hmmscan --cpu 4 --cut_ga --noali -o /dev/null --domtblout $c.domtbl $P $c.faa   # pressed DB; as the original game4_copies.domtbl
else
  $H/bin/hmmsearch --cpu 4 --cut_ga --noali -o /dev/null --domtblout $c.domtbl $P $c.faa
fi
echo "end=$(date -Is) domains=$(grep -vc '^#' $c.domtbl)"
