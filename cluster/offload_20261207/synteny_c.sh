#!/bin/bash
# Chain C synteny check run on the cluster, same recipe and input files as the Mac run
# (scripts/phase1b_pangenome/pg_synteny_allvsall.sh; .pep built on the Mac): DIAMOND 2.1.24 all-vs-all
# --outfmt 6 -e 1e-10 --max-target-seqs 5 --more-sensitive -p 6, MCScanX defaults. Returns the raw hits.
set -euo pipefail
g=$1; code=$2; E=$HOME/.conda/envs/eggplant_offload
echo "host=$(hostname) start=$(date -Is) genome=$g"
echo "cpu_model=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ //') avx2=$(grep -qw avx2 /proc/cpuinfo && echo yes || echo no)"
$E/bin/diamond version; echo "mcscanx package: $(ls $E/conda-meta | grep -i '^mcscanx-')"
gunzip -f $g.pep.gz; md5sum $g.pep ${code}_sl.gff
cp ${code}_sl.gff $g.gff
$E/bin/diamond makedb --in $g.pep -d $g --quiet
$E/bin/diamond blastp -q $g.pep -d $g -o $g.blast --outfmt 6 -e 1e-10 --max-target-seqs 5 --more-sensitive --quiet -p 6
$E/bin/MCScanX $g > mcscanx_$g.log 2>&1
md5sum $g.blast $g.collinearity; gzip -f $g.blast
echo "end=$(date -Is)"
