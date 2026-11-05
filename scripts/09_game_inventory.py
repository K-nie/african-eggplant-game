#!/usr/bin/env python
"""Figure 4: GAME/SGT steroidal-glycoalkaloid pathway inventory across the four
assembled Solanum genomes. Panel A = orthogroup copy-number matrix for the 11
verified reference genes. Panel B/C = confirmation gene trees for the two large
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
PULL = ROOT / "results" / "cluster_pull"
FIG = ROOT / "results" / "figures"
SRC = ROOT / "results" / "source_data"
for d in (FIG, SRC):
    d.mkdir(parents=True, exist_ok=True)

SPECIES = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
SP_IT = ["S. aethiopicum", "S. anguivi", "S. macrocarpon", "S. torvum"]
rows = list(csv.DictReader(open(PULL / "game/out/game_inventory.tsv"), delimiter="\t"))

# panel-letter styling (global rule: lowercase bold, top-left, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="left")

# ---------- Panel A: copy-number matrix ----------
fig = plt.figure(figsize=(9.6, 8.4))
axA = fig.add_axes([0.14, 0.63, 0.30, 0.29])
genes = [r["gene"] for r in rows]
ng = len(genes)
for i, r in enumerate(rows):          # rows top->bottom
    yy = ng - 1 - i
    for j, sp in enumerate(SPECIES):
        n = int(r[sp])
        # colour: 0 grey, 1 light, >1 highlighted expansion
        if n == 0:
            fc = "#DDDDDD"
        elif n == 1:
            fc = "#CFE8F3"
        else:
            fc = "#E69F00"
        axA.add_patch(Rectangle((j, yy), 1, 1, facecolor=fc,
                                edgecolor="white", linewidth=1.2))
        axA.text(j + 0.5, yy + 0.5, str(n), ha="center", va="center",
                 fontsize=7.5, fontweight="bold" if n > 1 else "normal",
                 color="black")
axA.set_xlim(0, 4); axA.set_ylim(0, ng)
axA.set_xticks([j + 0.5 for j in range(4)])
axA.set_xticklabels(SP_IT, style="italic", rotation=30, ha="right", fontsize=7)
axA.set_yticks([ng - 1 - i + 0.5 for i in range(ng)])
axA.set_yticklabels([g + " *" if g == "GAME4" else g for g in genes], fontsize=7.5)
# asterisk note (moved to the figure bottom so it clears the rotated x-axis species labels)
fig.text(0.04, 0.025,
         "* GAME4 raw orthogroup counts (5:4:5:1) inflated by dispersed P450 paralogs; "
         "true chr10 ortholog is 1:1:1:0 (Figs 8, S1, S9).",
         fontsize=6.0, color="#555555", ha="left")
axA.tick_params(length=0)
for s in axA.spines.values():
    s.set_visible(False)
# No baked-in title (global rule): the caption carries the descriptive title.
fig.text(0.03, 0.955, "a", **PANEL_KW)

# copy-number legend — vertical stack in the gap to the right of the matrix
axLg = fig.add_axes([0.455, 0.66, 0.14, 0.24]); axLg.axis("off")
for k, (lab, col) in enumerate([("absent in OG", "#DDDDDD"),
                                ("single-copy", "#CFE8F3"),
                                ("expanded (>1)", "#E69F00")]):
    y = 0.82 - k * 0.26
    axLg.add_patch(Rectangle((0.0, y), 0.16, 0.14, facecolor=col,
                             edgecolor="#999999", lw=0.5,
                             transform=axLg.transAxes, clip_on=False))
    axLg.text(0.22, y + 0.07, lab, va="center", fontsize=6.5,
              transform=axLg.transAxes)

# ---------- Panels B & C: confirmation trees ----------
OKABE = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
         "macrocarpon": "#E69F00", "torvum": "#CC79A7", "REF": "#000000"}

def sp_of(name):
    if name.startswith("REF"):
        return "REF"
    return name.split("__")[0]

def draw_tree(ax, nwk_path, title, subtitle):
    tree = Phylo.read(str(nwk_path), "newick")
    tree.ladderize()
    terms = tree.get_terminals()
    yo = {}
    for i, t in enumerate(terms):
        yo[id(t)] = len(terms) - i
    xo = {}
    def xlayout(cl, x0):
        x = x0 + (cl.branch_length or 0.0)
        xo[id(cl)] = x
        for ch in cl.clades:
            xlayout(ch, x)
    xlayout(tree.root, 0.0)
    def yfill(cl):
        if cl.is_terminal():
            return yo[id(cl)]
        ys = [yfill(ch) for ch in cl.clades]
        yo[id(cl)] = sum(ys) / len(ys)
        return yo[id(cl)]
    yfill(tree.root)
    xmax = max(xo.values())
    def draw(cl):
        px = xo[id(cl)]
        for ch in cl.clades:
            cx, cy = xo[id(ch)], yo[id(ch)]
            ax.plot([px, cx], [cy, cy], color="black", lw=0.7)
            draw(ch)
        if cl.clades:
            cys = [yo[id(ch)] for ch in cl.clades]
            ax.plot([px, px], [min(cys), max(cys)], color="black", lw=0.7)
    draw(tree.root)
    for t in terms:
        sp = sp_of(t.name)
        x, y = xo[id(t)], yo[id(t)]
        ax.plot(x, y, "o", markersize=4.0, color=OKABE[sp],
                markeredgecolor="black", markeredgewidth=0.3, zorder=5)
        lab = "tomato GAME ref" if sp == "REF" else t.name.split("__")[1]
        ax.text(x + xmax * 0.02, y, lab, va="center", fontsize=5.6,
                fontstyle="italic" if sp == "REF" else "normal")
    ax.set_xlim(-xmax * 0.02, xmax * 1.5)
    ax.set_ylim(0.3, len(terms) + 0.7)
    ax.set_yticks([]); ax.set_xticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    # No matplotlib title (global rule): the caption names each orthogroup. We
    # keep only the grey explanatory note — a data annotation, not a heading.
    ax.text(0, len(terms) + 0.5, subtitle, fontsize=6.5, color="#555555",
            va="bottom")

axB = fig.add_axes([0.62, 0.60, 0.35, 0.33])
draw_tree(axB, PULL / "game/confirm/OG0000319_GAME4.treefile",
          "GAME4 orthogroup (P450)",
          "true ortholog 1:1:1:0 (chr10; torvum has only the chr8 paralog); extra OG copies = dispersed P450 paralogs")
fig.text(0.55, 0.955, "b", **PANEL_KW)
axC = fig.add_axes([0.15, 0.10, 0.50, 0.38])
draw_tree(axC, PULL / "game/confirm/OG0000500_SGT1.treefile",
          "SGT1 orthogroup (sterol GT)",
          "tandem expansion to 5 copies in aethiopicum + anguivi")
fig.text(0.04, 0.52, "c", **PANEL_KW)

# species colour key (shared)
axK = fig.add_axes([0.70, 0.12, 0.26, 0.30]); axK.axis("off")
for k, sp in enumerate(SPECIES):
    axK.plot(0.05, 0.8 - k * 0.16, "o", markersize=5, color=OKABE[sp],
             markeredgecolor="black", markeredgewidth=0.3, transform=axK.transAxes)
    axK.text(0.12, 0.8 - k * 0.16, SP_IT[k], style="italic", fontsize=6,
             va="center", transform=axK.transAxes)
axK.plot(0.05, 0.8 - 4 * 0.16, "o", markersize=5, color="#000000",
         transform=axK.transAxes)
axK.text(0.12, 0.8 - 4 * 0.16, "S. lycopersicum reference", fontsize=6,
         va="center", transform=axK.transAxes)

for ext in ("pdf", "png", "tiff"):
    fig.savefig(FIG / f"Fig4_game_inventory.{ext}", dpi=600)
print("wrote Fig4 GAME inventory (pdf/png/tiff)")
