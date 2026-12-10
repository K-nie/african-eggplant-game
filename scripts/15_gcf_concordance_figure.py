#!/usr/bin/env python
"""Figure 8: gene-tree concordance at the single informative internal branch of
the RQ0 species tree. With four taxa the unrooted topology has one internal
bipartition, {aethiopicum, anguivi} | {macrocarpon, torvum}. Across the 2,000
single-copy-orthogroup gene trees, 1,800 (gCF = 90.0%) recover this branch; the
remaining loci split between the two discordant nearest-neighbour-interchange
resolutions (gDF1 = 7.8%, gDF2 = 2.2%), the expected footprint of incomplete
lineage sorting on a short internal branch. Left: species cladogram with the
branch annotated. Right: decomposition of the 2,000 loci.
"""
from pathlib import Path
import csv
from io import StringIO
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"]})
PULL = ROOT / "results" / "cluster_pull"
FIG = ROOT / "results" / "figures"
SRC = ROOT / "results" / "source_data"

TAXA = {"aethiopicum", "anguivi", "macrocarpon", "torvum"}
CONC = frozenset({"aethiopicum", "anguivi"})
CONC2 = frozenset({"macrocarpon", "torvum"})
D1 = (frozenset({"aethiopicum", "macrocarpon"}), frozenset({"anguivi", "torvum"}))
D2 = (frozenset({"aethiopicum", "torvum"}), frozenset({"anguivi", "macrocarpon"}))

# ---------- tally gene-tree resolutions ----------
c = Counter()
n = 0
with open(PULL / "phylo/concord/sco_genetrees.tre") as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        t = Phylo.read(StringIO(line), "newick")
        if {l.name for l in t.get_terminals()} != TAXA:
            continue
        n += 1
        pair = None
        for cl in t.get_nonterminals():
            names = {l.name for l in cl.get_terminals()}
            if len(names) == 2:
                pair = frozenset(names)
                break
        if pair in (CONC, CONC2):
            c["concordant"] += 1
        elif pair in D1:
            c["gDF1"] += 1
        elif pair in D2:
            c["gDF2"] += 1
        else:
            c["unresolved"] += 1

gcf = 100 * c["concordant"] / n
gdf1 = 100 * c["gDF1"] / n
gdf2 = 100 * c["gDF2"] / n
gdfp = 100 * c["unresolved"] / n

with open(SRC / "Fig8_gcf_decomposition.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["resolution", "topology", "n_loci", "percent"])
    w.writerow(["concordant", "(aeth,ang)|(mac,tor)", c["concordant"], f"{gcf:.1f}"])
    w.writerow(["gDF1", "(aeth,mac)|(ang,tor)", c["gDF1"], f"{gdf1:.1f}"])
    w.writerow(["gDF2", "(aeth,tor)|(ang,mac)", c["gDF2"], f"{gdf2:.1f}"])
    w.writerow(["gDFP", "unresolved/other", c["unresolved"], f"{gdfp:.1f}"])

# ---------- figure ----------
OKABE = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
         "macrocarpon": "#E69F00", "torvum": "#CC79A7"}
C_CONC = "#238B45"
C_D1 = "#969696"
C_D2 = "#CFCFCF"

W, H = 7.0, 2.75
fig = plt.figure(figsize=(W, H))
axT = fig.add_axes([0.05 / W, 0.15 / H, 3.30 / W, 2.40 / H])
axB = fig.add_axes([3.75 / W, 0.95 / H, 3.05 / W, 1.15 / H])

# panel-letter styling (global rule: bold, lowercase, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="left")

# --- Panel a: ggtree 4-taxon species cladogram with the gCF on the informative branch
# (scripts/95_maintext_figs_rebuild.R; placed at 1:1 print scale)
import matplotlib.image as _mpimg
axT.imshow(_mpimg.imread(str(ROOT / "results/figures/rebuild/FigS6a_gcf_tree.png")))
axT.axis("off")
fig.text(0.05 / W, 2.70 / H, "a", **PANEL_KW)

# --- Panel B: horizontal 100% stacked bar ---
segs = [("concordant\n(aeth,ang)|(mac,tor)", gcf, C_CONC),
        ("gDF1\n(aeth,mac)|(ang,tor)", gdf1, C_D1),
        ("gDF2\n(aeth,tor)|(ang,mac)", gdf2, C_D2)]
left = 0.0
below_y = [-0.45, -0.62]  # staggered y for the two narrow discordant labels
bi = 0
for lab, val, col in segs:
    axB.barh(0, val, left=left, color=col, edgecolor="white", height=0.6)
    if val >= 20:
        axB.text(left + val / 2, 0, f"{val:.1f}%", ha="center", va="center",
                 fontsize=9, color="white", fontweight="bold")
    else:
        yb = below_y[bi]; bi += 1
        axB.annotate(f"{val:.1f}%", xy=(left + val / 2, -0.3),
                     xytext=(left + val / 2, yb), ha="center", va="top",
                     fontsize=6.8, color="#444444",
                     arrowprops=dict(arrowstyle="-", lw=0.5, color="#999999"))
    left += val
axB.set_xlim(0, 100)
axB.set_ylim(-0.9, 0.5)
axB.set_yticks([])
axB.set_xlabel("percent of 2,000 single-copy gene trees", fontsize=7)
axB.tick_params(axis="x", labelsize=6.5)
for s in ("left", "right", "top"):
    axB.spines[s].set_visible(False)
# "Gene-tree concordance decomposition" was a panel title -> caption. The x-axis
# label and the per-segment legend already say what the bar shows.
fig.text(3.55 / W, 2.70 / H, "b", **PANEL_KW)

# legend for the bar
from matplotlib.patches import Patch
handles = [Patch(facecolor=C_CONC, label="concordant (gCF)"),
           Patch(facecolor=C_D1, label="discordant gDF1"),
           Patch(facecolor=C_D2, label="discordant gDF2")]
axB.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.35),
           ncol=3, fontsize=6.3, frameon=False, handlelength=1.2)

fig.savefig(FIG / "Fig8_gcf_concordance.pdf")
fig.savefig(FIG / "Fig8_gcf_concordance.png", dpi=600)
fig.savefig(FIG / "Fig8_gcf_concordance.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
print(f"gCF={gcf:.1f}% gDF1={gdf1:.1f}% gDF2={gdf2:.1f}% n={n}")
print("wrote Fig8_gcf_concordance.{pdf,png,tiff}")
