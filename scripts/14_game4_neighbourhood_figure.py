#!/usr/bin/env python
"""Figure 7: GAME4 orthogroup (OG0000319) members are cytochrome P450s dispersed
across chr6, chr8 and chr10 in every genome. Only the chr8 ~10-13 Mb locus is the
true 1:1:1:1 GAME4 ortholog (all four map to tomato Solyc12g006460 and form the
clean clade with the tomato reference); the remaining copies are neighbouring
cytochrome P450 paralogs that OrthoFinder merged into one orthogroup, inflating the
apparent GAME4 copy number (5/4/5/1). GAME4 itself is the CYP88B1 P450 (Itkin et al.
2013); the dispersed neighbours are generic P450s, not CYP72. Three chromosome
panels share the species lanes. Output stem keeps the legacy `cyp72` token.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
SRC = ROOT / "results" / "source_data"
FIG = ROOT / "results" / "figures"

OKABE = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
         "macrocarpon": "#E69F00", "torvum": "#CC79A7"}
SP_IT = {"aethiopicum": "S. aethiopicum", "anguivi": "S. anguivi",
         "macrocarpon": "S. macrocarpon", "torvum": "S. torvum"}
ORDER = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
YPOS = {sp: len(ORDER) - 1 - i for i, sp in enumerate(ORDER)}
CHROMS = ["chr6", "chr8", "chr10"]

rows = list(csv.DictReader(open(SRC / "Fig7_GAME4_cyp72.csv")))

fig, axes = plt.subplots(1, 3, figsize=(7.4, 3.2),
                         gridspec_kw={"width_ratios": [1, 1, 1]})
fig.subplots_adjust(left=0.14, right=0.985, top=0.80, bottom=0.20, wspace=0.28)

for ax, ch in zip(axes, CHROMS):
    sub = [r for r in rows if r["chrom"] == ch]
    span = 1.0  # Mb window below which two markers are treated as co-located
    for sp in ORDER:
        ax.axhline(YPOS[sp], color="#EEEEEE", lw=6, zorder=0)
    for sp in ORDER:
        lane = sorted([r for r in sub if r["species"] == sp],
                      key=lambda r: int(r["start"]))
        placed = []  # (mid, y) already drawn in this lane
        for r in lane:
            mid = (int(r["start"]) + int(r["end"])) / 2 / 1e6
            y = YPOS[sp]
            # vertical offset if a marker already sits within `span` Mb
            near = sum(1 for m, _ in placed if abs(m - mid) < span)
            if near:
                y += 0.16 * near
            placed.append((mid, y))
            if r["true_ortholog"] == "T":
                ax.scatter(mid, y, s=95, marker="*", color=OKABE[sp],
                           edgecolor="black", linewidth=0.6, zorder=4)
            else:
                ax.scatter(mid, y, s=34, marker="o", facecolor="white",
                           edgecolor=OKABE[sp], linewidth=1.2, zorder=3)
    # Chromosome used to be a per-panel set_title; it's a data identifier, not a
    # figure title, so fold it into the x-axis label (chrN (Mb)) where it can't be
    # mistaken for a baked-in heading.
    ax.set_ylim(-0.6, len(ORDER) - 0.4)
    ax.set_yticks(list(YPOS.values()))
    if ax is axes[0]:
        ax.set_yticklabels([SP_IT[sp] for sp in ORDER], style="italic", fontsize=7)
    else:
        ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(f"{ch} (Mb)", fontsize=6.5, labelpad=1)
    ax.tick_params(axis="x", labelsize=6, length=2, pad=1)
    for s in ("right", "top"):
        ax.spines[s].set_visible(False)

# shade the true-ortholog window on the chr8 panel
axes[1].axvspan(9, 14, color="#FFF3D6", zorder=-1)

# Figure title stripped -> caption. The three chromosome x-axis labels, the shaded
# chr8 window and the marker legend carry the panel's meaning.

legend = [
    Line2D([0], [0], marker="*", color="none", markerfacecolor="#555555",
           markeredgecolor="black", markersize=10,
           label="true GAME4 ortholog (chr8, → Solyc12g006460, 1:1:1:1)"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="white",
           markeredgecolor="#555555", markersize=7,
           label="P450 paralog (orthogroup inflation)"),
]
fig.legend(handles=legend, loc="lower center", ncol=2, fontsize=6.5,
           frameon=False, bbox_to_anchor=(0.55, 0.0))

for ext, kw in (("pdf", {}), ("png", {"dpi": 300}), ("tiff", {"dpi": 300})):
    fig.savefig(FIG / f"Fig7_GAME4_cyp72_neighbourhood.{ext}", **kw)
print("wrote Fig7_GAME4_cyp72_neighbourhood.{pdf,png,tiff}")
