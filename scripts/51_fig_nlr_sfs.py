#!/usr/bin/env python
"""Paper 2 — Supplementary Figure S2: folded site-frequency spectrum at NLR vs
matched-control genes, split by site class (RQ4 reviewer-response).

Visualises the persisted output of scripts/39_nlr_sfs.py. Nothing here recomputes
a statistic; it reads the aggregate summary and renders the two spectra the SFS
result rests on:

  A  nonsynonymous (N) folded SFS — NLR vs matched controls, minor-allele-frequency
     bins normalised to fractions. A deleterious-load signature would show the NLR
     N spectrum leaning further into the rare bin than its own synonymous baseline;
     it does not.
  B  synonymous (S) folded SFS — same panels. The NLR-vs-control offset present in
     A recurs here at neutral sites, marking it as genealogical/demographic (it
     tracks the higher NLR piS), not amino-acid selection.

Inputs (results/nlr_load/):
  nlr_sfs_summary.json   bin labels, per-class normalised spectra, chi-square shapes

Outputs (results/figures/):
  FigS2_nlr_sfs.{pdf,png,tiff}
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
LOAD = ROOT / "results/nlr_load"
SUMMARY = LOAD / "nlr_sfs_summary.json"
FIGDIR = ROOT / "results/figures"
STEM = "FigS2_nlr_sfs"

C_NLR = "#8c2d04"      # immune arsenal — warm/dark
C_CTRL = "#4a6d8c"     # matched controls — cool

plt.rcParams.update({
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.family": "sans-serif",
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150,
})


def fmt_p(p):
    if p is None or (isinstance(p, float) and not math.isfinite(p)):
        return "n/a"
    if p < 1e-3:
        return f"{p:.0e}".replace("e-0", "e-")
    return f"{p:.3g}"


def panel(ax, letter, title, labels, nlr, ctrl, chi2, p):
    x = np.arange(len(labels))
    w = 0.38
    ax.bar(x - w / 2, nlr, width=w, color=C_NLR, edgecolor="black",
           linewidth=0.5, label="NLR")
    ax.bar(x + w / 2, ctrl, width=w, color=C_CTRL, edgecolor="black",
           linewidth=0.5, label="matched control")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=35, ha="right")
    ax.set_xlabel("minor-allele-frequency bin")
    ax.set_ylabel("fraction of sites")
    ax.set_ylim(0, max(max(nlr), max(ctrl)) * 1.22)
    ax.set_title(f"  {title}", loc="left", fontsize=9)
    ax.text(-0.13, 1.06, letter, transform=ax.transAxes,
            fontweight="bold", fontsize=11, va="top", ha="left")
    ax.text(0.97, 0.95, rf"$\chi^2$ = {chi2:.1f}, $p$ = {fmt_p(p)}",
            transform=ax.transAxes, ha="right", va="top", fontsize=7,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#bbbbbb", lw=0.6))


def main():
    if not SUMMARY.exists():
        raise SystemExit(f"missing {SUMMARY} — run scripts/39_nlr_sfs.py first")
    with SUMMARY.open() as fh:
        s = json.load(fh)
    labels = s["bin_labels"]
    FIGDIR.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.4))
    panel(axes[0], "A", "Nonsynonymous sites", labels,
          s["NLR_N_norm"], s["control_N_norm"], s["chi2_N"], s["p_N"])
    panel(axes[1], "B", "Synonymous sites", labels,
          s["NLR_S_norm"], s["control_S_norm"], s["chi2_S"], s["p_S"])
    handles = [Patch(facecolor=C_NLR, edgecolor="black",
                     label=f"NLR (n={s['n_nlr_genes']} genes)"),
               Patch(facecolor=C_CTRL, edgecolor="black",
                     label=f"matched control (n={s['n_control_genes']} genes)")]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.94), w_pad=2.0)

    for ext in ("pdf", "png", "tiff"):
        out = FIGDIR / f"{STEM}.{ext}"
        fig.savefig(out, bbox_inches="tight", dpi=(600 if ext == "tiff" else 300))
        print(f"[write] {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
