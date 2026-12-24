#!/usr/bin/env python
"""Paper 1 — Supplemental Figure S1 of an earlier version: the full OG0000319 GAME4 gene tree.

The complete maximum-likelihood gene tree of orthogroup OG0000319 (MAFFT + IQ-TREE,
Q.PLANT+G4, 1000 ultrafast-bootstrap) including the 15 eggplant-clade members plus tomato
and potato GAME4. It shows that the GAME4 ortholog clade (chr8 + chr10 eggplant lineages,
sister to tomato/potato GAME4) is cleanly separated from the deep chr6 and chr8-81 Mb P450
paralogs that inflate the raw orthogroup count, and that the true GAME4 is the chr10 lineage.

Input : results/game4_identity/og0000319.treefile
Output: results/figures/FigS1_game4_genetree.{pdf,png,tiff}
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from io import StringIO
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]
TREE = ROOT / "results/game4_identity/og0000319.treefile"
OUT = ROOT / "results/figures/FigS1_game4_genetree"
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.linewidth": 0.6})
BLUE, VERM, GREY, GREEN = "#0072B2", "#D55E00", "#999999", "#009E73"

LABEL = {
    "aet_Solaet3_10g021600.1": ("S. aethiopicum chr10  — GAME4", BLUE),
    "ang_Solang8_10g021550.1": ("S. anguivi chr10", BLUE),
    "mac_Solmac3_10g020950.1": ("S. macrocarpon chr10", BLUE),
    "aet_Solaet3_08g005700.1": ("S. aethiopicum chr8  (annotated anchor; paralog)", VERM),
    "ang_Solang8_08g006260.1": ("S. anguivi chr8", VERM),
    "mac_Solmac3_08g005930.1": ("S. macrocarpon chr8", VERM),
    "tor_Soltor1_08g005850.1": ("S. torvum chr8", VERM),
    "TOMATO_GAME4_NP001352903": ("tomato GAME4 (Solyc12g006460)", GREEN),
    "POTATO_GAME4_XP006351981": ("potato GAME4", GREEN),
    "aet_Solaet3_06g020090.1": ("S. aethiopicum chr6 paralog", GREY),
    "ang_Solang8_06g020290.1": ("S. anguivi chr6 paralog", GREY),
    "mac_Solmac3_06g018450.1": ("S. macrocarpon chr6 paralog", GREY),
    "aet_Solaet3_08g021040.1": ("S. aethiopicum chr8-81Mb paralog", GREY),
    "ang_Solang8_08g022140.1": ("S. anguivi chr8-81Mb paralog", GREY),
    "aet_Solaet3_08g021050.1": ("S. aethiopicum chr8-81Mb paralog 2", GREY),
    "mac_Solmac3_08g019900.1": ("S. macrocarpon chr8-81Mb paralog", GREY),
    "mac_Solmac3_08g019910.1": ("S. macrocarpon chr8-81Mb paralog 2", GREY),
}


def main():
    tree = Phylo.read(StringIO(TREE.read_text()), "newick")
    tree.ladderize()
    tips = tree.get_terminals()
    ypos = {t: i for i, t in enumerate(tips)}

    def yof(cl):
        return ypos[cl] if cl.is_terminal() else sum(yof(c) for c in cl.clades) / len(cl.clades)

    fig, ax = plt.subplots(figsize=(7.0, 5.0))

    def draw(cl, x0):
        x = tree.distance(cl)
        y = yof(cl)
        if cl.is_terminal():
            lab, col = LABEL.get(cl.name, (cl.name, "black"))
            ax.plot([x0, x], [y, y], color="black", lw=0.8)
            ax.text(x + 0.008, y, lab, va="center", fontsize=6.2, color=col)
        else:
            ys = [yof(c) for c in cl.clades]
            ax.plot([x, x], [min(ys), max(ys)], color="black", lw=0.8)
            ax.plot([x0, x], [y, y], color="black", lw=0.8)
            if cl.confidence is not None and cl is not tree.root:
                ax.text(x - 0.006, y + 0.22, f"{int(cl.confidence)}", fontsize=5,
                        ha="right", color="#555")
            for c in cl.clades:
                draw(c, x)

    draw(tree.root, 0)
    ax.set_ylim(-0.6, len(tips) - 0.4)
    ax.set_xlim(-0.02, 1.9)
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("substitutions / site", fontsize=6.5)
    ax.legend(handles=[Patch(color=BLUE, label="GAME4 chr10 (true ortholog by synteny+expr)"),
                       Patch(color=VERM, label="chr8 lineage (transposed paralog)"),
                       Patch(color=GREEN, label="tomato / potato GAME4"),
                       Patch(color=GREY, label="deep P450 paralogs (chr6, chr8-81Mb)")],
              loc="lower right", frameon=False, fontsize=6)
    fig.tight_layout()
    for ext in ("pdf", "png", "tiff"):
        fig.savefig(f"{OUT}.{ext}", dpi=300)
    plt.close(fig)
    print(f"wrote {OUT.name}.{{pdf,png,tiff}}")


if __name__ == "__main__":
    main()
