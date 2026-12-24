#!/usr/bin/env bash
# Population contrast on the 9-locus set (BED edited 2026-12-22). Same scripts, settings and seeds as committed;
# only the locus set changed (and scripts/60 DP thresholds frozen at the 11-locus values).
set -euo pipefail
PY=${PY:-$HOME/miniconda3/envs/eggplant-phase1/bin/python}
L=results/game17_18_removal/logs
for s in 60_organ_contrast_qc 40_organ_frequency_contrast 51_organ_contrast_bootstrap 53_organ_contrast_matched_nulls 56_pbs_standardized 62_gene_level_partition_null; do
  echo "== $s $(date)"; $PY scripts/$s.py > $L/$s.log 2>&1; tail -3 $L/$s.log
done
# 40-accession label-concordant panel (README label_sensitivity_40acc: s40 -> s56 -> s53; then s62)
for s in s40_40acc s56_40acc s53_40acc s62_40acc; do
  echo "== $s $(date)"; $PY scripts/$s.py > $L/$s.log 2>&1; tail -3 $L/$s.log
done
