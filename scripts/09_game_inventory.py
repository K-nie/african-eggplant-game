#!/usr/bin/env python
"""Figure 4: GAME/SGT steroidal-glycoalkaloid pathway inventory across the four
assembled Solanum genomes. Panel A = orthogroup copy-number matrix for the 9
verified reference genes (GAME17/GAME18 removed 2026-12-22). Panel B/C = confirmation gene trees for the two large
orthogroups (GAME4, SGT1), showing that the GAME4 orthogroup count is inflated
by neighbouring P450 paralogs (true ortholog is single-copy) whereas the SGT1
count is a genuine tandem expansion in the aethiopicum+anguivi lineage.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from Bio import Phylo
from io import StringIO

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"],
                     "mathtext.fontset": "custom", "mathtext.it": "Arial:italic"})
PULL = ROOT / "results" / "cluster_pull"
FIG = ROOT / "results" / "figures"
SRC = ROOT / "results" / "source_data"
for d in (FIG, SRC):
    d.mkdir(parents=True, exist_ok=True)

SPECIES = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
SP_IT = ["S. aethiopicum", "S. anguivi", "S. macrocarpon", "S. torvum"]
rows = list(csv.DictReader(open(PULL / "game/out/game_inventory.tsv"), delimiter="\t"))
# GAME17 and GAME18 removed from the pathway set 2026-12-22: no ortholog in the four genomes; the inventory
# entries were best hits to paralogs (results/game17_18_orthology; Table_P1_mislabeled_best_hits.tsv).
rows = [r for r in rows if r["gene"] not in ("GAME17", "GAME18")]
# Ortholog counts corrected 2026-12-23 (results/pathway_ortholog_audit): the second OG member is not at the syntenic
# position and is not the pathway ortholog: GAME6 S. macrocarpon chr4 paralog fragment Solmac3_04g017210, GAME2
# S. torvum chr10 gene Soltor1_10g021360. GAME4 stays the OG count (asterisk; true ortholog 1:1:1:0).
for r in rows:
    if r["gene"] == "GAME6": r["macrocarpon"] = "1"
    if r["gene"] == "GAME2": r["torvum"] = "1"

# panel-letter styling (global rule: lowercase bold, top-left, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="left")

# ---------- layout (inches; printed size 7.0 in wide, journal maximum 7.0 x 9.0) ----------
# panel a across the top; b (GAME4) and c (SGT1) side by side beneath it at 1:1
# scale (rendered at their final size by scripts/95, so tip labels print at 6 pt);
# one shared species + UFBoot legend for both trees.
import matplotlib.image as _mpimg
from matplotlib.lines import Line2D

W, H = 7.0, 6.95
fig = plt.figure(figsize=(W, H))
def box(x, y, w, h):                         # inches from bottom-left -> figure fraction
    return fig.add_axes([x / W, y / H, w / W, h / H])
RB = ROOT / "results/figures/rebuild"
TREE_W, TREE_H = 3.45, 3.70                  # must match scripts/95 ggsv() sizes

# ---------- Panel a: copy-number matrix ----------
axA = box(1.05, 4.40, 4.0, 2.30)
genes = [r["gene"] for r in rows]
ng = len(genes)
for i, r in enumerate(rows):          # rows top->bottom
    yy = ng - 1 - i
    for j, sp in enumerate(SPECIES):
        n = int(r[sp])
        fc = "#DDDDDD" if n == 0 else ("#CFE8F3" if n == 1 else "#E69F00")
        axA.add_patch(Rectangle((j, yy), 1, 1, facecolor=fc,
                                edgecolor="white", linewidth=1.2))
        axA.text(j + 0.5, yy + 0.5, str(n), ha="center", va="center",
                 fontsize=7, fontweight="bold" if n > 1 else "normal", color="black")
axA.set_xlim(0, 4); axA.set_ylim(0, ng)
axA.set_xticks([j + 0.5 for j in range(4)])
axA.set_xticklabels(SP_IT, style="italic", fontsize=7)
axA.set_yticks([ng - 1 - i + 0.5 for i in range(ng)])
axA.set_yticklabels([g + " *" if g == "GAME4" else g for g in genes], fontsize=7)
axA.tick_params(length=0)
for s in axA.spines.values():
    s.set_visible(False)
fig.text(0.05 / W, 6.88 / H, "a", **PANEL_KW)

# copy-number key, to the right of the matrix
axLg = box(5.25, 5.05, 1.6, 1.0); axLg.axis("off")
for k, (lab, col) in enumerate([("absent in OG", "#DDDDDD"),
                                ("single-copy", "#CFE8F3"),
                                ("expanded (>1)", "#E69F00")]):
    y = 0.80 - k * 0.33
    axLg.add_patch(Rectangle((0.0, y), 0.13, 0.20, facecolor=col, edgecolor="#999999",
                             lw=0.5, transform=axLg.transAxes, clip_on=False))
    axLg.text(0.19, y + 0.10, lab, va="center", fontsize=6.5, transform=axLg.transAxes)

# ---------- Panels b, c: ggtree orthogroup trees (scripts/95) ----------
for x0, png, lab in [(0.05, "Fig4b_GAME4_tree.png", "b"), (3.55, "Fig4c_SGT1_tree.png", "c")]:
    ax = box(x0, 0.40, TREE_W, TREE_H); ax.axis("off")
    ax.imshow(_mpimg.imread(str(RB / png)))
    fig.text((x0 + 0.0) / W, 4.15 / H, lab, **PANEL_KW)

# ---------- shared legend for b and c ----------
OK = {"aethiopicum": "#0072B2", "anguivi": "#009E73", "macrocarpon": "#E69F00",
      "torvum": "#CC79A7"}
h_sp = [Line2D([], [], ls="", marker="o", ms=4.5, color=OK[s], label=t)
        for s, t in zip(SPECIES, SP_IT)]
h_sp.append(Line2D([], [], ls="", marker="o", ms=4.5, color="#111111",
                   label="S. lycopersicum reference"))
h_ub = [Line2D([], [], ls="", marker="o", ms=4.5, mfc="#BDBDBD", mec="#333333",
               mew=0.4, label="UFBoot 80–95"),
        Line2D([], [], ls="", marker="o", ms=4.5, mfc="#2F2F2F", mec="#333333",
               mew=0.4, label="UFBoot ≥95")]
leg = fig.legend(handles=h_sp + h_ub, loc="lower center", bbox_to_anchor=(0.5, 0.05 / H),
                 ncol=7, frameon=False, fontsize=6, handletextpad=0.25, columnspacing=0.9)
for t in leg.get_texts()[:5]:
    t.set_fontstyle("italic")

fig.savefig(FIG / "Fig4_game_inventory.pdf")
fig.savefig(FIG / "Fig4_game_inventory.png", dpi=600)
fig.savefig(FIG / "Fig4_game_inventory.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
print(f"wrote Fig4 GAME inventory {W} x {H} in (pdf/png/tiff)")
