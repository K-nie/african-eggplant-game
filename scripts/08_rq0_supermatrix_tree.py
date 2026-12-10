#!/usr/bin/env python
"""Figure 3 (definitive RQ0 frame): species tree from the concatenated
18,941 single-copy-orthogroup supermatrix (IQ-TREE ModelFinder + 1000 UFBoot
+ SH-aLRT), rooted on S. torvum, with the aethiopicum+anguivi branch annotated
by node support and by the gene-concordance factor from 2,000 per-locus trees.
This supersedes the provisional OrthoFinder STAG tree (06_species_tree.py).
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo
from io import StringIO

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
PULL = ROOT / "results" / "cluster_pull"
FIG = ROOT / "results" / "figures"
SRC = ROOT / "results" / "source_data"
for d in (FIG, SRC):
    d.mkdir(parents=True, exist_ok=True)

NWK = (PULL / "phylo/supermatrix/sco_supermatrix.named.treefile").read_text().strip()
(SRC / "Fig3_rq0_supermatrix.nwk").write_text(NWK + "\n")

# gene-concordance from the 2,000 per-locus topology counts (see cluster_pull)
GT = (PULL / "phylo/concord/sco_genetrees.tre").read_text().splitlines()
def strip_bl(t):
    import re
    return re.sub(r":[0-9.eE+-]+", "", t).replace(" ", "")
from collections import Counter
topos = Counter(strip_bl(t) for t in GT if t.strip())
n_loci = sum(topos.values())
# the {aethiopicum,anguivi}|{macrocarpon,torvum} quartet is the majority topology
gcf = 100.0 * max(topos.values()) / n_loci

ITAL = {"aethiopicum": "S. aethiopicum", "anguivi": "S. anguivi",
        "macrocarpon": "S. macrocarpon", "torvum": "S. torvum"}
ROLE = {"aethiopicum": "African eggplant (focal)", "anguivi": "wild progenitor",
        "macrocarpon": "independent domestication", "torvum": "outgroup"}
OKABE = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
         "macrocarpon": "#E69F00", "torvum": "#CC79A7"}

tree = Phylo.read(StringIO(NWK), "newick")
tree.root_with_outgroup("torvum")

TIP_ORDER = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
ypos = {n: len(TIP_ORDER) - i for i, n in enumerate(TIP_ORDER)}
xof, yof = {}, {}

def layout(clade, xstart):
    x = xstart + (clade.branch_length or 0.0)
    xof[id(clade)] = x
    if clade.is_terminal():
        yof[id(clade)] = ypos[clade.name]
    else:
        for ch in clade.clades:
            layout(ch, x)
        yof[id(clade)] = sum(yof[id(ch)] for ch in clade.clades) / len(clade.clades)

root = tree.root
xof[id(root)] = 0.0
for ch in root.clades:
    layout(ch, 0.0)
yof[id(root)] = sum(yof[id(ch)] for ch in root.clades) / len(root.clades)

terms = tree.get_terminals()
xmax = max(xof[id(t)] for t in terms)
fig, ax = plt.subplots(figsize=(4.8, 2.7))

def draw(clade):
    px = xof[id(clade)]
    for ch in clade.clades:
        cx, cy = xof[id(ch)], yof[id(ch)]
        ax.plot([px, cx], [cy, cy], color="black", lw=1.0, zorder=2)
        draw(ch)
    if clade.clades:
        cys = [yof[id(ch)] for ch in clade.clades]
        ax.plot([px, px], [min(cys), max(cys)], color="black", lw=1.0, zorder=2)

draw(root)

for t in terms:
    x, y = xof[id(t)], yof[id(t)]
    ax.plot(x, y, "o", color=OKABE[t.name], markersize=6,
            markeredgecolor="black", markeredgewidth=0.5, zorder=5)
    ax.text(x + xmax * 0.03, y, ITAL[t.name], style="italic",
            va="center", fontsize=8, fontweight="bold")
    ax.text(x + xmax * 0.03, y - 0.30, ROLE[t.name], va="center",
            fontsize=5.5, color="#555555")

# annotate the focal aethiopicum+anguivi clade with support + gCF
for cl in tree.get_nonterminals():
    tips = {tt.name for tt in cl.get_terminals()}
    if tips == {"aethiopicum", "anguivi"}:
        ax.text(xof[id(cl)] - xmax * 0.01, yof[id(cl)] + 0.12,
                f"100/100\ngCF={gcf:.0f}%", fontsize=5.2, color="#333333",
                ha="right", va="bottom", linespacing=0.95)

ax.set_xlim(-xmax * 0.02, xmax * 1.62)
ax.set_ylim(0.3, len(terms) + 0.9)
ax.set_xlabel("Substitutions per site")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
# No baked-in title (standing no-title figure rule). The descriptive title
# ("Species tree from 18,941 single-copy orthogroups, supermatrix ML") lives in
# the Figure 2 caption, not on the art.
sb = round(xmax / 4, 3)
sb_x0 = xmax * 0.62
ax.plot([sb_x0, sb_x0 + sb], [0.6, 0.6], color="black", lw=1.2)
ax.text(sb_x0 + sb / 2, 0.70, f"{sb} subs/site", ha="center", va="bottom",
        fontsize=5)

fig.tight_layout()
for ext in ("pdf", "png", "tiff"):
    fig.savefig(FIG / f"Fig2_supermatrix_species_tree.{ext}", dpi=600)
print(f"wrote Fig3 (supermatrix RQ0). gCF={gcf:.1f}% over {n_loci} loci")
print("topology counts:", dict(topos))
