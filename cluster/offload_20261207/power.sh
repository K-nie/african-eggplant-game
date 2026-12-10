#!/bin/bash
# Job 4a power: one family x cell x 5-replicate batch. Simulator SimulateMG94 (hyphy-analyses @ 21d0d5b028),
# tests BUSTED + RELAX, all HyPhy 2.5.101 (scripts/power_hyphy_run.py).
set -euo pipefail
E=$HOME/.conda/envs/eggplant_offload; fam=$1; fg=$2; mult=$3; r0=$4; r1=$5
echo "host=$(hostname) start=$(date -Is) cell=$fam/$fg/x$mult reps=$r0-$((r1-1))"
echo "cpu_model=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ //') avx2=$(grep -qw avx2 /proc/cpuinfo && echo yes || echo no)"
$E/bin/hyphy --version 2>&1 | head -1; $E/bin/python -c "import numpy,sys;print('python',sys.version.split()[0],'numpy',numpy.__version__)"
tar xzf power_bundle.tgz
HYPHY_BIN=$E/bin/hyphy $E/bin/python scripts/power_hyphy_run.py $fam $fg $mult $r0 $r1 power_${fam}_${fg}_${mult}_${r0}.jsonl
echo "end=$(date -Is)"
