#!/usr/bin/env python
"""Paper 1 — assemble the substitution-to-structure composite (mechanism panel D).

Stitches the per-enzyme PyMOL renders (scripts/46) into one publication figure that
makes the two-route argument visually: the S. macrocarpon coding route is not pure
neutral surface drift. GAME4/CYP88B1 carries a packed core cluster of substitutions
(firebrick spheres, RSA < 0.25), so it gets the hero panel; the other coding-burdened
enzymes ride along as small multiples. A quantitative strip underneath gives the
buried/surface split per enzyme and the paired stability predictions (ThermoMPNN
kcal/mol, ProteinMPNN nats) for the four families where ddG was computed.

Inputs:
  results/source_data/leadenz/struct/<FAM>_substructure.png   PyMOL renders (46)
  results/source_data/leadenz/struct/substitution_burial.tsv  per-residue RSA/burial (46)
  results/source_data/leadenz/ddg/<FAM>.ddg.tsv               ThermoMPNN + ProteinMPNN

Output (results/figures/):
  Fig_P1_mechanism_D_structure.{pdf,png}
"""
from __future__ import annotations
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
# Paper 1 font override (Benjamin, 2026-10-12): Times New Roman 10 pt, serif, for all
# matplotlib text. The structure panels are PyMOL-rendered PNGs pasted in as images;
# any text baked into those raster inputs is external and untouched here.
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
})
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
STRUCT = ROOT / "results/source_data/leadenz/struct"
DDG = ROOT / "results/source_data/leadenz/ddg"
FIGDIR = ROOT / "results/figures"

C_BUR = "#b32121"    # firebrick — buried (RSA < 0.25), matches PyMOL buried_c
C_SUR = "#4582b5"    # steel-blue — surface, matches PyMOL surface_c

HERO = "GAME4"
SMALL = ["GAME7", "GAME1", "GAME2", "GAME6", "GAME18", "SGT3", "GAME11", "SGT1"]
DDG_FAMS = ["GAME4", "GAME7", "GAME1", "GAME2"]  # families with computed stability


def load_img(fam, maxpx):
    """Load a render, downsampled so the composite PDF stays light.

    The source renders are 3000x2465; each composite panel is shown small, so
    embedding the full raster bloats the PDF and stalls the write. Downsampling to
    a panel-appropriate size keeps the figure crisp without the bloat.
    """
    im = Image.open(STRUCT / f"{fam}_substructure.png").convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    im = Image.alpha_composite(bg, im).convert("RGB")
    im.thumbnail((maxpx, maxpx), Image.LANCZOS)
    return np.asarray(im)


def load_burial():
    rows = []
    with (STRUCT / "substitution_burial.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            r["rsa"] = float(r["rsa"])
            rows.append(r)
    return rows


def load_ddg():
    out = {}
    for fam in DDG_FAMS:
        recs = []
        with (DDG / f"{fam}.ddg.tsv").open() as fh:
            for line in fh:
                if line.startswith("#") or line.startswith("family"):
                    continue
                f, mut, tm, pm, both = line.rstrip("\n").split("\t")
                recs.append((mut, float(tm), float(pm), both == "1"))
        out[fam] = recs
    return out


def burial_counts(rows):
    c = defaultdict(lambda: [0, 0])  # fam -> [buried, surface]
    for r in rows:
        c[r["family"]][0 if r["class"] == "buried" else 1] += 1
    return c


def add_render(ax, fam, counts):
    ax.imshow(load_img(fam, 1100))
    ax.axis("off")
    b, s = counts[fam]
    # Enzyme identifier as an in-axes category label, not a matplotlib title: a
    # grid of near-identical folds is unreadable without naming each render, so
    # this stays on the art (the descriptive title still lives in the caption).
    ax.text(0.5, 1.01, f"{fam}   {b}● / {s}●", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=8.0, color="#222",
            fontweight="bold")


def main():
    rows = load_burial()
    ddg = load_ddg()
    counts = burial_counts(rows)
    buried_keys = {(r["family"], f"{r['wt']}{r['pos']}{r['mut']}")
                   for r in rows if r["class"] == "buried"}

    fig = plt.figure(figsize=(13.2, 12.6))
    # No suptitle (global rule): the caption carries the descriptive title.

    gs = GridSpec(4, 4, figure=fig,
                  height_ratios=[1.35, 1.0, 1.0, 0.95],
                  hspace=0.19, wspace=0.05,
                  left=0.035, right=0.985, top=0.958, bottom=0.05)

    # hero GAME4 (2x2 top-left)
    axh = fig.add_subplot(gs[0:2, 0:2])
    axh.imshow(load_img(HERO, 1900))
    axh.axis("off")
    # Hero enzyme identifier as an in-axes label (not a title); the descriptive
    # "heaviest coding load" framing moves to the caption per the global rule.
    axh.text(0.5, 1.012, f"{HERO} / CYP88B1   {counts[HERO][0]}● buried / "
             f"{counts[HERO][1]}● surface", transform=axh.transAxes,
             ha="center", va="bottom", fontsize=9.6, fontweight="bold",
             color="#7a1f1f")
    axh.text(0.015, 0.02,
             "buried core cluster (res 125–198):\n"
             "V125I H136R P143S L149F H182Y V198I",
             transform=axh.transAxes, fontsize=7.6, va="bottom", ha="left",
             color=C_BUR,  # Paper 1: serif (Times New Roman), was monospace
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_BUR, lw=0.8,
                       alpha=0.92))
    axh.text(-0.04, 1.0, "a", transform=axh.transAxes, fontsize=11,
             fontweight="bold", va="top", ha="left", color="#000")

    # small multiples: 2 top-right, 2 in row1-right, 4 in row2
    slots = [gs[0, 2], gs[0, 3], gs[1, 2], gs[1, 3],
             gs[2, 0], gs[2, 1], gs[2, 2], gs[2, 3]]
    for cell, fam in zip(slots, SMALL):
        add_render(fig.add_subplot(cell), fam, counts)

    # bottom-left: stacked burial bars (all 9)
    axb = fig.add_subplot(gs[3, 0:2])
    order = [HERO] + SMALL
    bur = [counts[f][0] for f in order]
    sur = [counts[f][1] for f in order]
    x = np.arange(len(order))
    axb.bar(x, bur, color=C_BUR, edgecolor="white", lw=0.6, label="buried (RSA < 0.25)")
    axb.bar(x, sur, bottom=bur, color=C_SUR, edgecolor="white", lw=0.6, label="surface")
    for i, (b, s) in enumerate(zip(bur, sur)):
        if b:
            axb.text(i, b / 2, str(b), ha="center", va="center", fontsize=7,
                     color="white", fontweight="bold")
        axb.text(i, b + s + 0.15, str(b + s), ha="center", va="bottom", fontsize=7,
                 color="#333")
    axb.set_xticks(x)
    axb.set_xticklabels(order, rotation=40, ha="right", fontsize=8)
    axb.set_ylabel("substitutions", fontsize=8.5)
    # No baked-in title (global rule): the caption carries the descriptive title.
    axb.text(-0.10, 1.14, "b", transform=axb.transAxes, fontsize=11,
             fontweight="bold", va="top", ha="left", color="#000")
    axb.legend(fontsize=7.2, loc="upper right", frameon=False)
    axb.spines[["top", "right"]].set_visible(False)
    axb.tick_params(labelsize=7.5)
    axb.set_ylim(0, max(np.array(bur) + np.array(sur)) + 1.4)

    # bottom-right: paired stability predictions
    axd = fig.add_subplot(gs[3, 2:4])
    fam_col = {"GAME4": "#7a1f1f", "GAME7": "#b5651d",
               "GAME1": "#2f6f9e", "GAME2": "#2e7d4f"}
    for fam in DDG_FAMS:
        for mut, tm, pm, both in ddg[fam]:
            is_bur = (fam, mut) in buried_keys
            axd.scatter(tm, pm, s=48 if is_bur else 26,
                        c=fam_col[fam], edgecolors=C_BUR if is_bur else "none",
                        linewidths=1.5 if is_bur else 0, marker="o",
                        alpha=0.9, zorder=3)
            if both:
                axd.annotate(f"{fam} {mut}", (tm, pm), fontsize=6.4,
                             xytext=(4, 3), textcoords="offset points", color="#333")
    axd.axhline(2.0, color="#999", ls="--", lw=0.8)
    axd.axvline(1.0, color="#999", ls="--", lw=0.8)
    axd.set_xlabel("ThermoMPNN ΔΔG (kcal/mol, >0 destabilising)", fontsize=8.2)
    axd.set_ylabel("ProteinMPNN destab. (nats)", fontsize=8.2)
    # No baked-in title (global rule): the caption carries the descriptive title.
    axd.text(-0.10, 1.14, "c", transform=axd.transAxes, fontsize=11,
             fontweight="bold", va="top", ha="left", color="#000")
    axd.spines[["top", "right"]].set_visible(False)
    axd.tick_params(labelsize=7.5)
    fam_handles = [Patch(color=c, label=f) for f, c in fam_col.items()]
    fam_handles.append(plt.Line2D([0], [0], marker="o", color="w",
                       markerfacecolor="none", markeredgecolor=C_BUR, markersize=8,
                       markeredgewidth=1.5, label="buried residue"))
    axd.legend(handles=fam_handles, fontsize=6.6, loc="upper left", frameon=False,
               ncol=2)

    FIGDIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGDIR / f"Fig_P1_mechanism_D_structure.{ext}",
                    bbox_inches="tight", dpi=300 if ext == "png" else None)
    plt.close(fig)
    print("wrote Fig_P1_mechanism_D_structure to", FIGDIR)


if __name__ == "__main__":
    main()
