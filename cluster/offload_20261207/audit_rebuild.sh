#!/bin/bash
# Chain C synteny for one genome: genome + tomato longest-isoform all-vs-all (DIAMOND 2.1.24,
# --more-sensitive -e 1e-10 --max-target-seqs 5, 8 threads) then MCScanX defaults (-s 5 -m 25).
# Same recipe as the committed aeth_tomato.collinearity (2026-11-04, busco_env DIAMOND 2.1.24).
set -euo pipefail
g=$1; code=$2; E=$HOME/.conda/envs/eggplant_offload; D=$E/bin/diamond; M=$E/bin/MCScanX
echo "host=$(hostname) start=$(date -Is) genome=$g"
echo "cpu_model=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ //') avx2=$(grep -qw avx2 /proc/cpuinfo && echo yes || echo no)"
$D version; echo "mcscanx package: $(ls $E/conda-meta | grep -i '^mcscanx-')"
md5sum $g.longest.faa tomato.longest.faa ${code}_sl.gff
cat $g.longest.faa tomato.longest.faa > $g.pep
$D makedb --in $g.pep -d $g --quiet
$D blastp -q $g.pep -d $g --more-sensitive -e 1e-10 --max-target-seqs 5 -p 8 --quiet -o $g.blast
cp ${code}_sl.gff $g.gff
$M $g > mcscanx_$g.log 2>&1
md5sum $g.blast $g.collinearity
echo "end=$(date -Is)"
