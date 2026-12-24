# Figure 1 build (2026-12-08)

Panels a–d: `scripts/fig1_rideogram.R` (RIdeogram 0.2.2). Karyotypes `docs/manuscript/tbtools_inputs/chromosome_map/<sp>.chrlen.txt`
(chromosomes 1–12, to scale), gene density in 1 Mb windows (`GFFex` on `<sp>.genes.gff3`, gray #f0f0f0 → #4d4d4d), loci from
`results/tables/Table_P1_locus_coordinates.tsv`. GAME = blue circle #0072B2, sterol glucosyltransferase = orange square #E69F00,
chromosome-8 GAME4 copy = vermilion triangle #D55E00. Loci on one chromosome within 1 Mb share one marker (`<sp>.markers.tsv`):
the chromosome-7 cluster (GAME2, GAME11, GAME6, GAME1) in all four genomes, the SGT1 array (5 copies) in S. aethiopicum and
S. anguivi. Labelled: "GAME1, 2, 6, 11", "SGT1 ×5", the extra GAME6 (S. macrocarpon chr4) and GAME2 (S. torvum chr10) copies.

Labels (2026-12-09): every marker except the chromosome-8 GAME4 triangle carries its name from `<sp>.markers.tsv` (built from the locus table). Plain black Arial at the chromosome-number size; placed by collision checks against chromosome bars, markers, numbers and other labels: right of the marker, else left of its chromosome, else small vertical offsets, else vertical in the gap beside the marker.

Panel e and assembly: `scripts/fig1_assemble.py` (jcvi 1.2.7 used as a library; env `jcvi`, which additionally needed
`more-itertools`, `rich==12.6.0` and `setuptools<70`; LaTeX text switched off). S. aethiopicum vs tomato ITAG4.0 from the committed
MCScanX run (`docs/manuscript/tbtools_inputs/synteny/aeth_tomato.{gff,collinearity}`, 661 collinear blocks) in gray; anchor pairs
whose S. aethiopicum gene lies within 15 genes of a pathway locus (151 pairs) in the locus colour. The assembly removes RIdeogram's
per-panel legend, adds the text labels (Arial, white halo), rasterises each SVG at 600 dpi, and composes a–e with one shared legend.

Output: `figures_G3/Fig1_chromosome_maps.{tif,pdf}` — 7.0 × 8.77 in, 600 dpi, Arial (regular, bold, italic only), lowercase bold
panel letters, no in-figure titles; preview `results/figures/Fig1_chromosome_maps.png`. `python scripts/g3_figures.py fig1` runs both
scripts. Species per panel (for the legend): a S. aethiopicum, b S. anguivi, c S. macrocarpon, d S. torvum.
