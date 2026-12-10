#!/usr/bin/env python
"""Paper 1 - phylogenetically corrected GAME/SGT copy-number figure (Figure 17).

Maps copy-number departures onto the four-taxon species tree by parsimony so the
reader sees where each duplication/gain arose, not just which tips carry it. The
point of the correction: aethiopicum and its wild progenitor anguivi are sisters,
so a state they share is one ancestral event, not two independent observations.

Panel A: species tree (torvum outgroup) with per-branch copy-number events; the
anguivi+aethiopicum ancestral branch (SGT1 +4, GAME17 +1) is highlighted because
those changes predate aethiopicum domestication.
Panel B: tip x gene copy-number heatmap for the departure-carrying families.

Inputs (results/game_phylocorrect/):
  ancestral_states.tsv, branch_events.tsv
Output (results/figures/):
  Fig_P1_game_copynumber_phylo.{pdf,png,tiff}
"""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

# panel-letter styling (Paper 1 rule: bold, lowercase, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="left")

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
PC = ROOT / "results" / "game_phylocorrect"
FIG = ROOT / "results" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

anc = pd.read_csv(PC / "ancestral_states.tsv", sep="\t")
ev = pd.read_csv(PC / "branch_events.tsv", sep="\t")

# tip order top->bottom (outgroup first); y coordinates
TIP_Y = {"torvum": 3.0, "macrocarpon": 2.0, "anguivi": 1.0, "aethiopicum": 0.0}
ITAL = {"torvum": "S. torvum", "macrocarpon": "S. macrocarpon",
        "anguivi": "S. anguivi", "aethiopicum": "S. aethiopicum"}
# internal-node y = mean of descendant tips; x = cladogram depth
NODE = {
    "N0": (0.0, np.mean([TIP_Y[t] for t in TIP_Y])),
    "N1": (1.0, np.mean([TIP_Y[t] for t in ("macrocarpon", "anguivi", "aethiopicum")])),
    "N2": (2.0, np.mean([TIP_Y["anguivi"], TIP_Y["aethiopicum"]])),
}
TIP_X = 3.0

# branch endpoints: child -> (parent_xy, child_xy)
BRANCH = {
    "torvum": (NODE["N0"], (TIP_X, TIP_Y["torvum"])),
    "N1": (NODE["N0"], NODE["N1"]),
    "macrocarpon": (NODE["N1"], (TIP_X, TIP_Y["macrocarpon"])),
    "N2": (NODE["N1"], NODE["N2"]),
    "anguivi": (NODE["N2"], (TIP_X, TIP_Y["anguivi"])),
    "aethiopicum": (NODE["N2"], (TIP_X, TIP_Y["aethiopicum"])),
}

# which branch each event maps to (child node name parsed from "parent->child")
ev["child"] = ev["branch"].str.split("->").str[1]

fig = plt.figure(figsize=(7.2, 3.4))
gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.35)

# ---------- Panel A: species tree with branch events ----------
axA = fig.add_subplot(gs[0, 0])
axA.set_xlim(-0.3, 5.2); axA.set_ylim(-0.6, 3.6)
axA.axis("off")

def elbow(p, c, lw=1.6, color="black"):
    # square cladogram elbow: vertical at parent x, then horizontal to child
    axA.plot([p[0], p[0]], [p[1], c[1]], color=color, lw=lw, solid_capstyle="round")
    axA.plot([p[0], c[0]], [c[1], c[1]], color=color, lw=lw, solid_capstyle="round")

# highlight the shared anguivi+aethiopicum ancestral branch (N1->N2)
elbow(*BRANCH["N2"], lw=3.4, color="#D55E00")
for b in ("torvum", "N1", "macrocarpon", "anguivi", "aethiopicum"):
    elbow(*BRANCH[b])

# tip labels
for t, y in TIP_Y.items():
    tag = ITAL[t] + ("  (wild outgroup)" if t == "torvum" else
                     "  (wild progenitor)" if t == "anguivi" else
                     "  (domesticated)" if t == "aethiopicum" else
                     "  (independent domestication)")
    axA.text(TIP_X + 0.12, y, ITAL[t], va="center", ha="left", fontsize=7.5,
             style="italic", fontweight="bold" if t == "aethiopicum" else "normal")
    axA.text(TIP_X + 0.12, y - 0.26, tag.split("  ")[1], va="center", ha="left",
             fontsize=5.6, color="#555555")

# event boxes at branch midpoints
def event_label(child):
    sub = ev[ev["child"] == child]
    if sub.empty:
        return None
    parts = []
    for _, r in sub.iterrows():
        sign = "+" if r["delta"] > 0 else "−"
        amb = "*" if r["ambiguous"] else ""
        gname = "SGT1 (sterol GT)" if r["gene"] == "SGT1" else r["gene"]
        parts.append(f"{gname} {sign}{abs(int(r['delta']))}{amb}")
    return "\n".join(parts)

EV_COL = {"N2": "#D55E00"}  # shared ancestral branch events in the highlight colour
for child, (p, c) in BRANCH.items():
    lbl = event_label(child)
    if lbl is None:
        continue
    mx, my = (p[0] + c[0]) / 2, (p[1] + c[1]) / 2
    col = EV_COL.get(child, "#333333")
    off = 0.30 if child in ("N2", "N1") else 0.34
    axA.text(mx, my + off, lbl, ha="center", va="bottom", fontsize=6.0,
             color=col, fontweight="bold" if child == "N2" else "normal",
             linespacing=1.15,
             bbox=dict(boxstyle="round,pad=0.18", fc="white",
                       ec=col, lw=0.8, alpha=0.95))

# This italic line is an in-panel explanatory annotation on the highlighted
# branch, not a figure title, so it stays. The "Copy-number events mapped by
# parsimony" set_title was a baked-in title and moves to the caption.
axA.text(2.0, -0.5, "shared ancestral gains predate domestication",
         ha="center", va="top", fontsize=5.8, style="italic", color="#D55E00")
axA.text(-0.10, 1.10, "a", transform=axA.transAxes, **PANEL_KW)

# ---------- Panel B: copy-number heatmap (departure families) ----------
axB = fig.add_subplot(gs[0, 1])
DEP = ["GAME2", "GAME6", "GAME17", "GAME18", "GAME7", "GAME4", "SGT1"]
TIPS_ORD = ["torvum", "macrocarpon", "anguivi", "aethiopicum"]  # top->bottom
mat = anc.set_index("gene").loc[DEP, TIPS_ORD].astype(int)
M = mat.values.T  # rows=tips, cols=genes

im = axB.imshow(M, cmap="Blues", aspect="auto", vmin=0, vmax=5)
axB.set_xticks(range(len(DEP))); axB.set_xticklabels(DEP, rotation=45, ha="right", fontsize=6.5)
axB.set_yticks(range(len(TIPS_ORD)))
axB.set_yticklabels([ITAL[t] for t in TIPS_ORD], style="italic", fontsize=7)
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M[i, j]
        axB.text(j, i, str(v), ha="center", va="center", fontsize=6.5,
                 color="white" if v >= 3 else "#222222")
# divider + group labels: SGT1 (last column) is a UGT80 sterol glucosyltransferase, not a GAME gene.
_sgt_col = DEP.index("SGT1")
axB.axvline(_sgt_col - 0.5, color="#333333", lw=1.1, zorder=5)
axB.text((_sgt_col - 1) / 2.0, -0.72, "GAME genes", ha="center", va="bottom",
         fontsize=6.0, fontweight="bold", color="#333333")
axB.text(_sgt_col, -0.72, "sterol GT", ha="center", va="bottom",
         fontsize=6.0, fontweight="bold", color="#D55E00")
axB.set_ylim(M.shape[0] - 0.5, -1.05)  # headroom for the group labels; keep top->bottom order
# Panel title dropped -> caption; the gene x-ticks, tip y-labels and colourbar
# already name what each cell is.
axB.text(-0.28, 1.10, "b", transform=axB.transAxes, **PANEL_KW)
cb = fig.colorbar(im, ax=axB, fraction=0.046, pad=0.04)
cb.set_label("copies", fontsize=6.5); cb.ax.tick_params(labelsize=6)

# Footnote wrapped to three short lines kept under panel a (left region), clear of panel b's
# rotated gene labels (which the tight_layout rect lifts into the reserved bottom band).
fig.text(0.01, 0.012,
         "* branch assignment ambiguous under parsimony (root state unresolved).\n"
         "   GAME4 = 1:1:1:0 (true chr10 ortholog in S. aethiopicum/anguivi/macrocarpon, absent in S. torvum).\n"
         "   GAME7 = 1:1:1:0 (true ortholog Solyc07g062510; S. torvum has no full-length GAME7, only a CYP72\n"
         "   fragment array). As with GAME18, the torvum-branch gain/loss is ambiguous for GAME4 and GAME7.",
         fontsize=5.2, color="#555555", ha="left", va="bottom", linespacing=1.35)

fig.tight_layout(rect=(0, 0.14, 1, 1))
for ext in ("pdf", "png", "tiff"):
    fig.savefig(FIG / f"Fig_P1_game_copynumber_phylo.{ext}", dpi=600)
# staged copy for the manuscript upload folder
DELIV = ROOT / "docs" / "manuscript" / "manuscript_pass_tables"
fig.savefig(DELIV / "FigS10_sankoff_copynumber.png", dpi=600)
print("wrote Fig_P1_game_copynumber_phylo (pdf/png/tiff) + FigS10_sankoff_copynumber.png")
