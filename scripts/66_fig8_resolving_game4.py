#!/usr/bin/env python
"""Paper 1 — new main Figure 8 "Resolving GAME4" (reviewer pass).

  a  OG0000319 ML gene tree (pruned to the GAME4 superclade: chr8 + chr10 eggplant lineages +
     tomato + potato GAME4), UFBoot on the key nodes; chr10 = true GAME4, chr8 = transposed paralog.
  b  synteny of the +/-15 flanking genes around the chr10 and chr8 copies, coloured by the tomato
     chromosome of each neighbour (chr10 window = tomato chr12; chr8 window = tomato chr8).
  c  genome-mapped RNA-seq coverage (MAPQ>=20 unique reads) over the chr8 and chr10 copies in one
     leaf (SRR8640119) and one fruit (SRR8640171) library.
  d  earlier (chromosome-8 lineage) vs chromosome-10 copy value for every GAME4 statistic.
"""
from pathlib import Path
import json, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.gridspec import GridSpec
from io import StringIO
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]
GID = ROOT / "results/game4_identity"
GFF = ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"
OUT = ROOT / "results/figures/Fig8_resolving_game4"
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.linewidth": 0.6,
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                     "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
BLUE, VERM, GREY, LGREY, GREEN = "#0072B2", "#D55E00", "#999999", "#d9d9d9", "#009E73"
FOCAL = {"chr10": "Solaet3_10g021600", "chr8": "Solaet3_08g005700"}
KEEP = ["aet_Solaet3_08g005700.1", "ang_Solang8_08g006260.1", "mac_Solmac3_08g005930.1",
        "tor_Soltor1_08g005850.1", "aet_Solaet3_10g021600.1", "ang_Solang8_10g021550.1",
        "mac_Solmac3_10g020950.1", "TOMATO_GAME4_NP001352903", "POTATO_GAME4_XP006351981"]
LAB = {"aet_Solaet3_08g005700.1": ("aeth chr8 (paralog)", VERM),
       "ang_Solang8_08g006260.1": ("anguivi chr8", VERM),
       "mac_Solmac3_08g005930.1": ("macrocarpon chr8", VERM),
       "tor_Soltor1_08g005850.1": ("torvum chr8", VERM),
       "aet_Solaet3_10g021600.1": ("aeth chr10 = GAME4", BLUE),
       "ang_Solang8_10g021550.1": ("anguivi chr10", BLUE),
       "mac_Solmac3_10g020950.1": ("macrocarpon chr10", BLUE),
       "TOMATO_GAME4_NP001352903": ("tomato GAME4", GREEN),
       "POTATO_GAME4_XP006351981": ("potato GAME4", GREEN)}


def panel_tree(ax):
    tree = Phylo.read(StringIO(GID.joinpath("og0000319.treefile").read_text()), "newick")
    mrca = tree.common_ancestor([t for t in tree.get_terminals() if t.name in KEEP])
    # layout: tips get y in order; x = depth (branch-length sum from mrca)
    tips = mrca.get_terminals()
    ypos = {}
    for i, t in enumerate(tips):
        ypos[t] = i
    def depth(cl):
        return mrca.distance(cl)
    def yof(cl):
        if cl.is_terminal():
            return ypos[cl]
        return sum(yof(c) for c in cl.clades) / len(cl.clades)
    def draw(cl, x0):
        x = depth(cl)
        y = yof(cl)
        if cl.is_terminal():
            lab, col = LAB.get(cl.name, (cl.name, GREY))
            ax.plot([x0, x], [y, y], color="black", lw=0.8)
            ax.text(x + 0.01, y, lab, va="center", fontsize=6, color=col)
        else:
            ys = [yof(c) for c in cl.clades]
            ax.plot([x, x], [min(ys), max(ys)], color="black", lw=0.8)   # vertical
            ax.plot([x0, x], [y, y], color="black", lw=0.8)              # branch to cl
            if cl.confidence is not None and cl is not mrca:
                ax.text(x - 0.004, y + 0.18, f"{int(cl.confidence)}", fontsize=5,
                        ha="right", color="#444")
            for c in cl.clades:
                draw(c, x)
    draw(mrca, 0)
    ax.set_ylim(-0.6, len(tips) - 0.4)
    ax.set_xlim(-0.02, 0.9)
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("substitutions / site", fontsize=6)
    # in-plot sentence removed (belongs in the legend)


def load_window(chrom):
    genes = []
    for ln in GFF.read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 9 or f[2] != "gene" or f[0] != chrom:
            continue
        gid = re.search(r"ID=gene:([^;]+)", f[8])
        tom = re.search(r"sollyc4\.0_ID=Solyc(\d+)g", f[8])
        genes.append((int(f[3]), gid.group(1) if gid else "NA",
                      int(tom.group(1)) if tom else None))
    genes.sort()
    ids = [g[1] for g in genes]
    ci = ids.index(FOCAL[chrom]) if FOCAL[chrom] in ids else len(genes) // 2
    return genes[max(0, ci - 15):ci + 16], FOCAL[chrom]


def tcol(c):
    return BLUE if c == 12 else VERM if c == 8 else (LGREY if c is None else GREY)


def panel_synteny(ax):
    for chrom, y0, lab in [("chr10", 1.15, "chr10 copy  →  tomato chr12 block"),
                           ("chr8", 0.15, "chr8 copy  →  tomato chr8 block")]:
        win, focal = load_window(chrom)
        for k, (pos, gid, tom) in enumerate(win):
            foc = gid == focal
            ax.add_patch(Rectangle((k, y0), 0.85, 0.7, facecolor=tcol(tom),
                         edgecolor="black" if foc else "none", lw=1.4 if foc else 0))
        ax.text(0, y0 + 0.75, lab, fontsize=6, fontweight="bold")
    ax.set_xlim(-0.5, 32); ax.set_ylim(-0.2, 2.1)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.legend(handles=[Patch(facecolor=BLUE, label="tomato chr12"),
                       Patch(facecolor=VERM, label="tomato chr8"),
                       Patch(facecolor=GREY, label="other"),
                       Patch(facecolor=LGREY, label="no tag")],
              loc="upper center", ncol=2, frameon=False, fontsize=5.5,
              bbox_to_anchor=(0.5, -0.02))


def panel_coverage(ax):
    cov = json.loads(GID.joinpath("coverage.json").read_text())
    cands = [("Solaet3_08g005700", "chr8\nparalog", VERM),
             ("Solaet3_10g021600", "chr10\nGAME4", BLUE)]
    x = 0; ticks = []; labs = []
    for lib, lt in [("leaf_SRR8640119", "leaf"), ("fruit_SRR8640171", "fruit")]:
        for gid, gt, col in cands:
            r = cov[lib][gid]["reads_q20"]
            ax.bar(x, r, color=col, edgecolor="black", lw=0.4, width=0.8)
            ax.text(x, r + 14, str(r), ha="center", fontsize=6)
            ticks.append(x); labs.append(gt); x += 1
        x += 0.7
    ax.set_xticks(ticks); ax.set_xticklabels(labs, fontsize=5.5)
    ax.set_ylabel("unique reads (MAPQ ≥ 20)", fontsize=6)
    ax.set_ylim(0, 820)
    ax.text(0.25, 1.03, "leaf", transform=ax.transAxes, ha="center", fontsize=6)
    ax.text(0.78, 1.03, "fruit", transform=ax.transAxes, ha="center", fontsize=6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def panel_oldnew(ax):
    # left column: earlier GAME4 values (chromosome-8 lineage); right: chromosome-10 copy.
    # dagger = codon-test values from the alignment that used the S. torvum chromosome-8 paralog as outgroup
    # (results/table6_branch_subs/README.md); asterisk = aBSREL signal on the chromosome-6 paralog clade.
    # Both symbols are explained in the legend. S. macrocarpon substitutions: resolved count under the stated rule
    # (scripts/table6_branch_substitutions.py: chromosome-8 copies 3, chromosome-10 copy 11).
    ax.set_xlim(0, 1); ax.set_ylim(0.0, 1.0)
    ax.axis("off")
    P = r"$\it{P}$"
    rows = [("statistic", "chromosome-8 lineage", "chromosome-10 copy"),
            ("gene", "08g005700", "10g021600"),
            (f"BUSTED {P}", "0.012\u2020", "0.176"),
            (rf"RELAX {P} ($\it{{k}}$)", "0.145 (2.82)\u2020", "0.520 (0.56)"),
            ("aBSREL (domesticated branches)", "1.5 \u00d7 10$^{-6}$*", f"none ({P} \u2265 0.41)"),
            (r"organ $F_{\rm ST}$", "0.36", "0.140"),
            (f"matched-null {P}", "0.085", "0.449"),
            (r"$\it{S.\,macrocarpon}$ substitutions", "3", "11"),
            ("fruit TPM", "0 (silent)", "53"),
            ("PBS vs genome baseline", "fruit", "background")]
    nr = len(rows)
    for i, (a, b, c) in enumerate(rows):
        y = 1 - (i + 0.6) / nr
        hd = (i == 0)
        ax.text(0.00, y, a, fontsize=5.8, fontweight="bold" if hd else "normal", va="center")
        ax.text(0.47, y, b, fontsize=5.8, fontweight="bold" if hd else "normal",
                va="center", color="black" if hd else VERM)
        ax.text(0.76, y, c, fontsize=5.8, fontweight="bold" if hd else "normal",
                va="center", color="black" if hd else BLUE)
        if hd:
            ax.plot([0, 1], [y - 0.55/nr, y - 0.55/nr], color="black", lw=0.6)


def main():
    # printed size 7.0 in wide (journal maximum 7.0 x 9.0), reading order a, b, c, d:
    # a (tree) across the top, b (long horizontal gene map) full width directly under
    # it, c (coverage) and d (statistics) side by side on the bottom row.
    # a and b are rendered by scripts/95 at exactly these sizes and placed 1:1.
    import matplotlib.image as _mpimg
    RB = ROOT / "results/figures/rebuild"
    W, H = 7.0, 7.82
    fig = plt.figure(figsize=(W, H))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / H, w / W, h / H])
    axA = box(0.05, 5.25, 6.90, 2.45); axA.imshow(_mpimg.imread(str(RB / "Fig6a_GAME4_9tip_tree.png"))); axA.axis("off")
    axB = box(0.00, 2.80, 7.00, 2.25); axB.imshow(_mpimg.imread(str(RB / "Fig6b_GAME4_neighbourhoods.png"))); axB.axis("off")
    axC = box(0.55, 0.55, 2.00, 1.90); panel_coverage(axC)
    axD = box(2.95, 0.12, 3.95, 2.35); panel_oldnew(axD)
    for (x, y), lab in [((0.05, 7.78), "a"), ((0.05, 5.15), "b"), ((0.05, 2.65), "c"), ((2.80, 2.65), "d")]:
        fig.text(x / W, y / H, lab, fontsize=11, fontweight="bold", va="top", ha="left")
    fig.savefig(f"{OUT}.pdf")
    fig.savefig(f"{OUT}.png", dpi=600)
    fig.savefig(f"{OUT}.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"wrote {OUT.name}.{{pdf,png,tiff}} at {W} x {H} in")


if __name__ == "__main__":
    main()
