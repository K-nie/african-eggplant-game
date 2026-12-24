#!/usr/bin/env bash
# Supplemental Figure S13: the GAME17/GAME18 gene tree (results/game17_18_orthology/1c_tree, IQ-TREE round 2),
# drawn with ggtree (scripts/game17_18_orthology/08_tree_figure.R), Arial, 183 x 247 mm, 600 dpi LZW TIFF + PDF.
set -euo pipefail
RS=${RSCRIPT:-$HOME/miniconda3/envs/asrfig_r45_ggtree405/bin/Rscript}
$RS scripts/game17_18_orthology/08_tree_figure.R figures_G3/FigS14_GAME17_18_gene_tree 600 177.8 228.6   # 7.0 x 9.0 in (journal maximum)
