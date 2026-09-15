#!/usr/bin/env python
"""Paper 1 — per-structure figures (PNG + PDF) with residues pinned by leader arrows.

The PyMOL renders (scripts/46) show substituted residues as spheres coloured by burial,
but a bare corner list of residue IDs makes the reader hunt for each sphere. Instead,
this draws a leader-line arrow from a margin label to the *actual* residue on the fold.

Getting the residue's render pixel is done by colour, not by projection maths: script 46
emits a second "calibration" render of the SAME view with every substituted residue in a
UNIQUE hue. Here we find each hue's centroid in that calibration image — the exact pixel
PyMOL drew the sphere at — and point the arrow there (an analytic projection drifted badly
on multi-domain folds like SGT1/SGT3, so we sidestep it entirely). Labels are firebrick
(buried, RSA < 0.25) or steel-blue (surface); the count header stays top-left.

Inputs:
  results/source_data/leadenz/struct/<FAM>_substructure.png    PyMOL render (46)
  results/source_data/leadenz/struct/<FAM>_calib.png           unique-hue calib render (46)
  results/source_data/leadenz/struct/substitution_colors.tsv   residue -> calib RGB (46)

Output:
  results/source_data/leadenz/struct/<FAM>_substructure_labeled.{png,pdf}
"""
from __future__ import annotations
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

STRUCT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis"
              "/results/source_data/leadenz/struct")

C_BUR = "#b32121"   # firebrick — buried
C_SUR = "#4582b5"   # steel-blue — surface
COLOR_TOL = 55      # RGB distance for matching a residue's unique calib hue


def load_colors():
    by = defaultdict(list)
    with (STRUCT / "substitution_colors.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            by[r["family"]].append({
                "sub": r["sub"], "cls": r["class"], "rsa": float(r["rsa"]),
                "rgb": np.array([int(r["r"]), int(r["g"]), int(r["b"])]),
            })
    return by


def detect_centroids(fam, residues):
    """Find each residue's sphere centroid in the calibration render by its unique hue."""
    calib = np.asarray(Image.open(STRUCT / f"{fam}_calib.png").convert("RGB")).astype(int)
    for r in residues:
        d = np.sqrt(((calib - r["rgb"]) ** 2).sum(2))
        mask = d < COLOR_TOL
        if mask.sum() < 20:          # sphere fully occluded / missing
            r["px"] = r["py"] = None
            continue
        ys, xs = np.where(mask)
        r["px"], r["py"] = float(xs.mean()), float(ys.mean())


def flatten(png: Path):
    im = Image.open(png).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return Image.alpha_composite(bg, im).convert("RGB")


def place_labels(residues, W):
    """Split residues by image half, then stack labels down the nearer margin sorted by
    height so the leader lines don't cross."""
    vis = [r for r in residues if r["px"] is not None]
    left = sorted([r for r in vis if r["px"] < W / 2], key=lambda r: r["py"])
    right = sorted([r for r in vis if r["px"] >= W / 2], key=lambda r: r["py"])
    out = []
    for grp, xside, ha in ((left, -0.035, "right"), (right, 1.035, "left")):
        n = len(grp)
        ys = np.linspace(0.88, 0.05, n) if n > 1 else ([0.5] if n else [])
        for r, ly in zip(grp, ys):
            out.append((r, xside, ly, ha))
    return out


def render(fam, residues):
    detect_centroids(fam, residues)
    img = flatten(STRUCT / f"{fam}_substructure.png")
    W, H = img.size
    fig = plt.figure(figsize=(W / 300 * 1.34, H / 300))
    ax = fig.add_axes([0.17, 0.02, 0.66, 0.96])
    ax.imshow(img)
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")

    nb = sum(r["cls"] == "buried" for r in residues)
    ns = len(residues) - nb
    ax.text(0.02, 0.985, fam, transform=ax.transAxes, fontsize=17,
            fontweight="bold", va="top", ha="left", color="#222")
    ax.text(0.02, 0.945, f"{nb} buried ●  /  {ns} surface ●",
            transform=ax.transAxes, fontsize=10.5, va="top", ha="left", color="#444")

    for r, lx, ly, ha in place_labels(residues, W):
        col = C_BUR if r["cls"] == "buried" else C_SUR
        ax.scatter([r["px"]], [r["py"]], s=42, facecolor=col, edgecolor="white",
                   linewidths=1.0, zorder=6)
        ax.annotate(
            f"{r['sub']}  (RSA {r['rsa']:.2f})",
            xy=(r["px"], r["py"]), xycoords="data",
            xytext=(lx, ly), textcoords="axes fraction",
            ha=ha, va="center", fontsize=9.5, family="monospace",
            fontweight="bold", color=col, zorder=7,
            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.1,
                            shrinkA=1, shrinkB=4, mutation_scale=12),
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=col, lw=0.8,
                      alpha=0.92))

    for ext in ("png", "pdf"):
        fig.savefig(STRUCT / f"{fam}_substructure_labeled.{ext}",
                    dpi=300 if ext == "png" else None)
    plt.close(fig)


def main():
    by = load_colors()
    fams = [p.name.replace("_substructure.png", "")
            for p in sorted(STRUCT.glob("*_substructure.png"))]
    for fam in fams:
        render(fam, by[fam])
        nb = sum(r["cls"] == "buried" for r in by[fam])
        ns = len(by[fam]) - nb
        miss = sum(r.get("px") is None for r in by[fam])
        tag = f" ({miss} occluded)" if miss else ""
        print(f"{fam}: {nb} buried / {ns} surface{tag} -> {fam}_substructure_labeled.png/.pdf")
    print(f"wrote {len(fams)} labeled per-structure figures to {STRUCT}")


if __name__ == "__main__":
    main()
