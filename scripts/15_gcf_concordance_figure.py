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

fig = plt.figure(figsize=(7.4, 3.0))
axT = fig.add_axes([0.02, 0.10, 0.42, 0.78])
axB = fig.add_axes([0.56, 0.24, 0.40, 0.52])

# panel-letter styling (global rule: bold, lowercase, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="left")

# --- Panel A: species cladogram (tor,(mac,(aeth,ang))) ---
# tip y positions
y = {"aethiopicum": 3, "anguivi": 2, "macrocarpon": 1, "torvum": 0}
x_tip = 3.0
# node x positions (cladogram depths)
x_ae_ang = 2.0   # (aeth,ang) node
x_mac = 1.0      # (mac,(aeth,ang)) node
x_root = 0.0
lw = 1.8
# aeth, ang tips
for sp in ("aethiopicum", "anguivi"):
    axT.plot([x_ae_ang, x_tip], [y[sp], y[sp]], color="grey25" if False else "#333333", lw=lw)
    axT.scatter(x_tip, y[sp], color=OKABE[sp], s=42, zorder=5)
    axT.text(x_tip + 0.12, y[sp], f"S. {sp}", va="center", ha="left",
             style="italic", fontsize=8)
# (aeth,ang) clade vertical + the INFORMATIVE branch (highlighted)
axT.plot([x_ae_ang, x_ae_ang], [y["anguivi"], y["aethiopicum"]], color="#333333", lw=lw)
y_ae_ang = (y["aethiopicum"] + y["anguivi"]) / 2
axT.plot([x_mac, x_ae_ang], [y_ae_ang, y_ae_ang], color=C_CONC, lw=3.4, zorder=4,
         solid_capstyle="round")
# mac tip
axT.plot([x_mac, x_tip], [y["macrocarpon"], y["macrocarpon"]], color="#333333", lw=lw)
axT.scatter(x_tip, y["macrocarpon"], color=OKABE["macrocarpon"], s=42, zorder=5)
axT.text(x_tip + 0.12, y["macrocarpon"], "S. macrocarpon", va="center", ha="left",
         style="italic", fontsize=8)
# node mac vertical
axT.plot([x_mac, x_mac], [y["macrocarpon"], y_ae_ang], color="#333333", lw=lw)
y_mac_node = (y["macrocarpon"] + y_ae_ang) / 2
# torvum tip (root)
axT.plot([x_root, x_tip], [y["torvum"], y["torvum"]], color="#333333", lw=lw)
axT.scatter(x_tip, y["torvum"], color=OKABE["torvum"], s=42, zorder=5)
axT.text(x_tip + 0.12, y["torvum"], "S. torvum", va="center", ha="left",
         style="italic", fontsize=8)
axT.plot([x_root, x_mac], [y_mac_node, y_mac_node], color="#333333", lw=lw)
axT.plot([x_root, x_root], [y["torvum"], y_mac_node], color="#333333", lw=lw)

x_branch = (x_mac + x_ae_ang) / 2
axT.annotate(f"gCF = {gcf:.1f}%", xy=(x_branch, y_ae_ang), xytext=(0, 10),
             textcoords="offset points", ha="center", va="bottom",
             fontsize=9, fontweight="bold", color=C_CONC)
axT.annotate(f"{c['concordant']:,}/{n:,} loci", xy=(x_branch, y_ae_ang),
             xytext=(0, -20), textcoords="offset points", ha="center", va="top",
             fontsize=6.5, color=C_CONC)
axT.set_xlim(-0.2, 5.2)
axT.set_ylim(-0.6, 3.6)
axT.axis("off")
# Panel letter only — the "Species tree" heading was a baked-in panel title, so it
# moves to the caption; the cladogram plus its gCF annotation identify the panel.
fig.text(0.02, 0.97, "a", **PANEL_KW)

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
axB.set_ylim(-0.7, 0.5)
axB.set_yticks([])
axB.set_xlabel("percent of 2,000 single-copy gene trees", fontsize=7)
axB.tick_params(axis="x", labelsize=6.5)
for s in ("left", "right", "top"):
    axB.spines[s].set_visible(False)
# "Gene-tree concordance decomposition" was a panel title -> caption. The x-axis
# label and the per-segment legend already say what the bar shows.
fig.text(0.50, 0.83, "b", **PANEL_KW)

# legend for the bar
from matplotlib.patches import Patch
handles = [Patch(facecolor=C_CONC, label="concordant (gCF)"),
           Patch(facecolor=C_D1, label="discordant gDF1"),
           Patch(facecolor=C_D2, label="discordant gDF2")]
axB.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.35),
           ncol=3, fontsize=6.3, frameon=False, handlelength=1.2)

for ext, kw in (("pdf", {}), ("png", {"dpi": 300}), ("tiff", {"dpi": 300})):
    fig.savefig(FIG / f"Fig8_gcf_concordance.{ext}", **kw)
print(f"gCF={gcf:.1f}% gDF1={gdf1:.1f}% gDF2={gdf2:.1f}% n={n}")
print("wrote Fig8_gcf_concordance.{pdf,png,tiff}")
