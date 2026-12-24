#!/usr/bin/env python
"""Paper 1 — Supplemental Figure S11 of an earlier version (reviewer pass): GAME4 synteny.

Replaces the old chr8 CYP neighbourhood panel with the synteny evidence that resolves GAME4
identity (README 26): the true GAME4 is the chr10 copy sitting in a tomato-chr12-syntenic
block (the ancestral GAME4 position), while the previously-annotated chr8 copy sits in a
tomato-chr8 block — a transposed paralog — even though BOTH carry the same Solyc12g006460
best-hit tag. Two tracks, each the +/-15-gene window around a copy, every gene coloured by the
tomato chromosome of its sollyc4.0_ID; the GAME4 copy marked.

Input : data/genomes/aethiopicum/Saethiopicum_genes.gff3
Output: results/figures/FigS11_game4_synteny.{pdf,png,tiff}
"""
from pathlib import Path
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
GFF = ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"
OUT = ROOT / "results/figures/FigS11_game4_synteny"

plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.linewidth": 0.6})

FOCAL = {"chr10": "Solaet3_10g021600", "chr8": "Solaet3_08g005700"}
WIN = 15


def load_genes_on(chrom):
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
    return genes


def tomato_color(chrnum):
    if chrnum is None:
        return "#d9d9d9"
    if chrnum == 12:
        return "#0072B2"   # chr12 = ancestral GAME4 position (blue)
    if chrnum == 8:
        return "#D55E00"   # chr8 = transposed-paralog block (vermillion)
    return "#CCCCCC"       # other tomato chr (grey)


def main():
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 3.2))
    titles = {
        "chr10": "GAME4  Solaet3_10g021600 (chr10)  —  window maps to tomato chr12 (syntenic: true GAME4)",
        "chr8":  "paralog  Solaet3_08g005700 (chr8)  —  window maps to tomato chr8 (transposed paralog)",
    }
    for ax, chrom in zip(axes, ("chr10", "chr8")):
        genes = load_genes_on(chrom)
        ids = [g[1] for g in genes]
        if FOCAL[chrom] in ids:
            ci = ids.index(FOCAL[chrom])
        else:
            ci = len(genes) // 2
        lo, hi = max(0, ci - WIN), min(len(genes), ci + WIN + 1)
        window = genes[lo:hi]
        for k, (pos, gid, tom) in enumerate(window):
            focal = (gid == FOCAL[chrom])
            ax.add_patch(plt.Rectangle((k, 0), 0.82, 1.0,
                         facecolor=tomato_color(tom),
                         edgecolor="black" if focal else "none",
                         lw=1.6 if focal else 0))
            if focal:
                ax.annotate("GAME4" if chrom == "chr10" else "chr8 paralog\n(Solyc12g006460 tag)",
                            (k + 0.4, 1.05), ha="center", va="bottom",
                            fontsize=6.5, fontweight="bold")
        ax.set_xlim(-0.4, len(window) + 0.2)
        ax.set_ylim(0, 1.7)
        ax.set_yticks([]); ax.set_xticks([])
        for s in ("top", "right", "left", "bottom"):
            ax.spines[s].set_visible(False)
        ax.text(0, 1.5, titles[chrom], fontsize=7, fontweight="bold")
    axes[0].text(-0.03, 1.18, "a", transform=axes[0].transAxes,
                 fontsize=11, fontweight="bold", va="top")
    axes[1].text(-0.03, 1.18, "b", transform=axes[1].transAxes,
                 fontsize=11, fontweight="bold", va="top")
    legend = [Patch(facecolor="#0072B2", label="tomato chr12 (ancestral GAME4)"),
              Patch(facecolor="#D55E00", label="tomato chr8 (paralog block)"),
              Patch(facecolor="#CCCCCC", label="other tomato chr"),
              Patch(facecolor="#d9d9d9", label="no tomato tag")]
    axes[1].legend(handles=legend, loc="lower center", ncol=4, frameon=False,
                   fontsize=6, bbox_to_anchor=(0.5, -0.35))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    for ext in ("pdf", "png", "tiff"):
        fig.savefig(f"{OUT}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    # print the window composition for the record
    for chrom in ("chr10", "chr8"):
        genes = load_genes_on(chrom)
        ids = [g[1] for g in genes]
        ci = ids.index(FOCAL[chrom]) if FOCAL[chrom] in ids else len(genes)//2
        win = genes[max(0, ci-WIN):ci+WIN+1]
        from collections import Counter
        c = Counter(g[2] for g in win)
        print(f"{chrom} {FOCAL[chrom]}: window tomato-chr composition {dict(c)}")
    print(f"wrote {OUT.name}.{{pdf,png,tiff}}")


if __name__ == "__main__":
    main()
