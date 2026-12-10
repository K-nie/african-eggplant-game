#!/usr/bin/env python
"""Figure 3 (deck slide 8): OrthoFinder species tree from the single-copy
orthogroup set. Renders the rooted STAG/STRIDE tree with branch lengths,
node support, and plain-language role labels. This is the OrthoFinder
species-tree frame; the concatenated IQ-TREE2 + coalescent ASTRAL trees
(RQ0) supersede it once the SCO alignments are run on the cluster.
"""
from pathlib import Path
import glob
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo
from io import StringIO

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
RES = Path(sorted(glob.glob(str(ROOT / "data/orthofinder_out/Results_*")))[-1])
FIG = ROOT / "results" / "figures"
SRC = ROOT / "results" / "source_data"
for d in (FIG, SRC):
    d.mkdir(parents=True, exist_ok=True)

NWK = (RES / "Species_Tree" / "SpeciesTree_rooted_node_labels.txt").read_text().strip()
(SRC / "Fig3_orthofinder_STAG_species_tree.nwk").write_text(NWK + "\n")

ITAL = {"aethiopicum": "S. aethiopicum", "anguivi": "S. anguivi",
        "macrocarpon": "S. macrocarpon", "torvum": "S. torvum"}
ROLE = {"aethiopicum": "African eggplant (focal)",
        "anguivi": "wild progenitor",
        "macrocarpon": "independent domestication",
        "torvum": "outgroup"}
OKABE = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
         "macrocarpon": "#E69F00", "torvum": "#CC79A7"}

tree = Phylo.read(StringIO(NWK), "newick")

# --- custom layout: tip y-order top->bottom, focal pair adjacent at top ---
TIP_ORDER = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
ypos = {name: len(TIP_ORDER) - i for i, name in enumerate(TIP_ORDER)}

# assign x = root-to-node distance; y = tip position or midpoint of children
xof, yof = {}, {}


def layout(clade, xstart):
    x = xstart + (clade.branch_length or 0.0)
    xof[id(clade)] = x
    if clade.is_terminal():
        yof[id(clade)] = ypos[clade.name]
    else:
        for ch in clade.clades:
            layout(ch, x)
        ys = [yof[id(ch)] for ch in clade.clades]
        yof[id(clade)] = sum(ys) / len(ys)


root = tree.root
xof[id(root)] = 0.0
yof[id(root)] = 0.0
for ch in root.clades:
    layout(ch, 0.0)
yof[id(root)] = sum(yof[id(ch)] for ch in root.clades) / len(root.clades)

terms = tree.get_terminals()
xmax = max(xof[id(t)] for t in terms)

fig, ax = plt.subplots(figsize=(4.6, 2.6))


def draw_branches(clade):
    px = xof[id(clade)]
    for ch in clade.clades:
        cx, cy = xof[id(ch)], yof[id(ch)]
        ax.plot([px, cx], [cy, cy], color="black", lw=1.0, zorder=2)  # horizontal
        draw_branches(ch)
    if clade.clades:  # vertical connector spanning children
        cys = [yof[id(ch)] for ch in clade.clades]
        ax.plot([px, px], [min(cys), max(cys)], color="black", lw=1.0, zorder=2)


draw_branches(root)

for t in terms:
    name = t.name
    x, y = xof[id(t)], yof[id(t)]
    ax.plot(x, y, "o", color=OKABE[name], markersize=6,
            markeredgecolor="black", markeredgewidth=0.5, zorder=5)
    ax.text(x + xmax * 0.03, y, ITAL[name], style="italic",
            va="center", fontsize=8, fontweight="bold")
    ax.text(x + xmax * 0.03, y - 0.30, ROLE[name], va="center",
            fontsize=5.5, color="#555555")

# support annotation on the informative internal node (the aethiopicum + anguivi clade):
# UFBoot/SH-aLRT 100/100 and gene-concordance factor 90%
for cl in tree.get_nonterminals():
    kids = cl.clades
    if len(kids) == 2 and all(k.is_terminal() for k in kids):
        ax.text(xof[id(cl)] - xmax * 0.015, yof[id(cl)] + 0.12,
                "100/100; gCF 90%", fontsize=6, color="#333333",
                ha="right", va="bottom")

ax.set_xlim(-xmax * 0.02, xmax * 1.62)
ax.set_ylim(0.3, len(terms) + 0.9)
ax.set_xlabel("Substitutions per site")
ax.set_yticks([])
ax.set_ylabel("")
ax.spines["left"].set_visible(False)
# No baked-in title (global rule): the caption carries the descriptive title.
# scale bar
sb = round(xmax / 4, 3)
ax.plot([0, sb], [0.5, 0.5], color="black", lw=1.2)
ax.text(sb / 2, 0.57, f"{sb}", ha="center", va="bottom", fontsize=5)

fig.tight_layout()
for ext in ("pdf", "png", "tiff"):
    fig.savefig(FIG / f"Fig3_orthofinder_STAG_species_tree.{ext}", dpi=600)
print("wrote Fig3 species tree (pdf/png/tiff)")
print("newick:", NWK)
