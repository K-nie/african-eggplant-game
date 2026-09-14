#!/usr/bin/env python
"""RQ5 Supplementary Figure S1: per-clade fold confidence and selection load.

Three panels sharing one clade order (sorted by fold confidence):
  A  per-fold whole-model mean AlphaFold2 pLDDT of the folded representative,
     read from the ColabFold scores_rank_001 JSON -- the same quantity behind the
     manuscript's "mean 78.7, range 70.2-85.3"; all clades clear the pLDDT >= 70
     confidence gate marked as a reference line
  B  fraction of testable codon columns drawing a MEME or FUBAR selection call
  C  share of selected, structure-mapped residues that land on the LRR-exposed
     surface (in_lrr AND rSASA >= 0.20)

All numbers are read from the canonical `--call either` Stage C outputs and the
ColabFold score JSONs; this script computes nothing new, it only summarises per
clade for display.

Inputs (results/nlr_selection/):
  alphafold/<clade>/*scores_rank_001*.json  per-fold per-residue pLDDT
  lrr_surface_sites.tsv                      per-residue lrr_surface / selected flags
  clade_selection_summary.tsv                per-clade frac_selected

Output (results/figures/):
  FigS1_clade_fold_selection_overview.{pdf,png}
"""
from __future__ import annotations
import csv, json, glob, statistics
from pathlib import Path
from collections import defaultdict

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
SELDIR = ROOT / "results/nlr_selection"
AFDIR = SELDIR / "alphafold"
SITES = SELDIR / "lrr_surface_sites.tsv"
SUMMARY = SELDIR / "clade_selection_summary.tsv"
FIG = ROOT / "results/figures/FigS1_clade_fold_selection_overview"
PLDDT_GATE = 70.0


def load_per_clade():
    # whole-model mean pLDDT from the ColabFold scores JSON (matches manuscript)
    plddt = {}
    for f in glob.glob(str(AFDIR / "NLRclade_*/*scores_rank_001*.json")):
        clade = Path(f).parent.name
        with open(f) as fh:
            plddt[clade] = statistics.mean(json.load(fh)["plddt"])

    # selected-on-surface share from the per-residue mapping
    sel_n = defaultdict(int)
    sel_surf_n = defaultdict(int)
    with SITES.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("selected") == "1":
                c = row["clade"]
                sel_n[c] += 1
                if row.get("lrr_surface") == "1":
                    sel_surf_n[c] += 1

    frac_sel = {}
    with SUMMARY.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            frac_sel[row["clade"]] = float(row["frac_selected"])

    rows = []
    for c in sorted(plddt):
        rows.append({
            "clade": c,
            "plddt": plddt[c],
            "frac_sel": frac_sel.get(c, float("nan")),
            "surf_share": (sel_surf_n[c] / sel_n[c]) if sel_n[c] else float("nan"),
        })
    rows.sort(key=lambda d: d["plddt"])  # ascending -> lowest at bottom of barh
    return rows


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    style = ROOT / "config" / "eggplant_pub.mplstyle"
    if style.exists():
        plt.style.use(str(style))

    PLDDT_C, SEL_C, SURF_C = "#0072B2", "#009E73", "#D55E00"
    rows = load_per_clade()
    n = len(rows)
    labels = [d["clade"].replace("NLRclade_", "") for d in rows]
    y = np.arange(n)

    fig, (axA, axB, axC) = plt.subplots(
        1, 3, figsize=(7.5, 8.0), sharey=True,
        gridspec_kw={"wspace": 0.12})

    axA.barh(y, [d["plddt"] for d in rows], color=PLDDT_C, height=0.7)
    axA.axvline(PLDDT_GATE, color="0.35", ls="--", lw=0.8)
    axA.set_xlim(60, 90)
    axA.set_xlabel("Mean pLDDT")
    axA.set_title("A  Fold confidence", loc="left", fontweight="bold", fontsize=7)
    axA.set_yticks(y)
    axA.set_yticklabels(labels, fontsize=4.5)
    axA.set_ylabel(f"NLR clade ({n} folded)")
    axA.set_ylim(-0.6, n - 0.4)
    axA.text(PLDDT_GATE, n - 0.3, " gate 70", color="0.35", fontsize=5,
             ha="left", va="top")

    axB.barh(y, [100 * d["frac_sel"] for d in rows], color=SEL_C, height=0.7)
    axB.set_xlabel("Codons under selection (%)")
    axB.set_title("B  Selection load", loc="left", fontweight="bold", fontsize=7)

    axC.barh(y, [100 * d["surf_share"] for d in rows], color=SURF_C, height=0.7)
    axC.set_xlim(0, 100)
    axC.set_xlabel("Selected residues on\nLRR-exposed surface (%)")
    axC.set_title("C  Surface targeting", loc="left", fontweight="bold", fontsize=7)

    for ax in (axA, axB, axC):
        ax.tick_params(axis="x", labelsize=6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}.{ext}", dpi=600)
    print(f"clades plotted={n}")
    print(f"pLDDT range={min(d['plddt'] for d in rows):.1f}-{max(d['plddt'] for d in rows):.1f}")
    print(f"wrote {FIG}.pdf/.png")


if __name__ == "__main__":
    main()
