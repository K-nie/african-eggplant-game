#!/usr/bin/env python3
"""figures_G3/figure_manifest.tsv: pixel size, printed width and file sizes of the rebuilt figures, and a row for the new
GAME17/GAME18 gene-tree supplemental figure. Other columns are kept."""
import csv, os
from PIL import Image
M = "figures_G3/figure_manifest.tsv"
rows = list(csv.DictReader(open(M), delimiter="\t")); cols = list(rows[0].keys())
def stats(stem):
    im = Image.open(f"figures_G3/{stem}.tif")
    return {"printed_width_in": f"{im.size[0] / 600:.2f}", "pixel_width_x_height": f"{im.size[0]} x {im.size[1]}",
            "tiff_size_MB": f"{os.path.getsize(f'figures_G3/{stem}.tif') / 1e6:.2f}", "pdf_size_MB": f"{os.path.getsize(f'figures_G3/{stem}.pdf') / 1e6:.2f}"}
for r in rows:
    stem = r["tiff_file_name"].rsplit(".", 1)[0]
    if stem in ("Fig1_chromosome_maps", "Fig4_inventory", "Fig7_selection_tests", "Fig8_organ_contrast", "FigS11_PBS_background",
                "FigS10_copynumber_on_tree", "FigS13_gilo_tissue_expression", "FigS14_GAME17_18_gene_tree",
                "FigS1_gene_trees", "FigS3_PBS_bootstrap", "FigS5_matched_null", "FigS8_copy_number"):
        r.update(stats(stem))
if not any(r["tiff_file_name"] == "FigS14_GAME17_18_gene_tree.tif" for r in rows):
    new = {c: "" for c in cols}
    new.update(current_figure_number="Supplemental Figure S13",
               content_description="ML gene tree of the GAME17/GAME18 UGT family with tomato paralogs and eggplant-clade homologs (ggtree)",
               tiff_file_name="FigS14_GAME17_18_gene_tree.tif", dpi="600", color_mode="RGB", font_family="Arial",
               panel_letters_present="none", smallest_font_pt="4.3")
    new.update(stats("FigS14_GAME17_18_gene_tree")); rows.append(new)
for tif, num, desc, letters in (("FigS10_copynumber_on_tree.tif", "Supplemental Figure S10", "Copy-number changes mapped onto the species tree by parsimony (a) and copy number per species for the families with changes (b)", "a, b"),
                                ("FigS13_gilo_tissue_expression.tif", "Supplemental Figure S12", "Expression of the nine GAME/SGT genes across Gilo organs (PRJNA523664 tissue atlas)", "none"),
                                ("FigS1_gene_trees.tif", "Supplemental Figure S1", "Gene trees of the nine GAME/SGT families (GAME4 = full OG0000319 tree with tomato and potato)", "a-i"),
                                ("FigS3_PBS_bootstrap.tif", "Supplemental Figure S3", "Bootstrap of the organ contrast, nine loci: PBS with 95% CI (a) and partition sign stability (b)", "a, b"),
                                ("FigS5_matched_null.tif", "Supplemental Figure S5", "SNP-count-matched null for gene-level FST, nine loci, with empirical P", "none"),
                                ("FigS8_copy_number.tif", "Supplemental Figure S8", "Copy number of the nine GAME/SGT genes in the four genomes", "none")):
    if not any(r["tiff_file_name"] == tif for r in rows):
        new = {c: "" for c in cols}; new.update(current_figure_number=num, content_description=desc, tiff_file_name=tif, dpi="600", color_mode="RGB",
                                                font_family="Arial", panel_letters_present=letters)
        new.update(stats(tif[:-4])); rows.append(new)
with open(M, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
