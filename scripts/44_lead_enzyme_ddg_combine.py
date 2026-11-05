#!/usr/bin/env python
"""Paper 1 — combine the cluster ΔΔG scores for the lead GAME enzymes with the local
substitution characterization, and render the ΔΔG summary figure.

Reads the per-family two-predictor ΔΔG tables pulled back from the HTCondor cluster
(results/source_data/leadenz/ddg/<FAM>.ddg.tsv), joins the Grantham severity +
wild-site conservation from Table_P1_lead_enzyme_variants.tsv, computes mean pLDDT of
each folded WT scaffold (ColabFold stores per-residue pLDDT in the PDB B-factor), and
writes:

  results/tables/Table_P1_lead_enzyme_ddg.tsv          combined per-substitution table
  results/figures/Fig_P1_lead_enzyme_ddg.{pdf,png}     two-predictor agreement + fold QC

Confident structural-consequence call = both predictors destabilising (both_destab=1
in the cluster merge: ThermoMPNN ΔΔG >= 1 kcal/mol AND ProteinMPNN pmpnn_destab >= 2).
"""
from __future__ import annotations
from pathlib import Path
import glob
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DDGDIR = ROOT / "results/source_data/leadenz/ddg"
FOLDDIR = ROOT / "results/source_data/leadenz/fold"
VARTAB = ROOT / "results/tables/Table_P1_lead_enzyme_variants.tsv"
TAB = ROOT / "results/tables/Table_P1_lead_enzyme_ddg.tsv"
FIG = ROOT / "results/figures/Fig_P1_lead_enzyme_ddg"

DDG_KCAL = 1.0
PMPNN_LLR = 2.0
C_BOTH = "#b3402a"
C_ONE = "#e0a458"
C_NONE = "#8a97a4"

# Paper 1 font override (Benjamin, 2026-10-12): Times New Roman 10 pt, serif.
plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150,
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
})


def load_variants():
    """{(fam, mutation) -> (grantham, wild_conserved)}; mutation == wt+pos+mut."""
    out = {}
    for ln in VARTAB.read_text().splitlines():
        if ln.startswith("#") or ln.startswith("family"):
            continue
        f, pos, wt, mut, g, cons = ln.split("\t")
        out[(f, f"{wt}{pos}{mut}")] = (float(g), int(cons))
    return out


def load_ddg():
    rows = []
    for path in sorted(glob.glob(str(DDGDIR / "*.ddg.tsv"))):
        for ln in Path(path).read_text().splitlines():
            if ln.startswith("#") or ln.startswith("family"):
                continue
            fam, mut, dt, dp, both = ln.split("\t")
            rows.append((fam, mut,
                         None if dt == "NA" else float(dt),
                         None if dp == "NA" else float(dp),
                         int(both)))
    return rows


def mean_plddt(fam):
    hits = glob.glob(str(FOLDDIR / f"{fam}_*relaxed_rank_001*.pdb"))
    if not hits:
        return None
    bfac = []
    for ln in Path(hits[0]).read_text().splitlines():
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            try:
                bfac.append(float(ln[60:66]))
            except ValueError:
                pass
    return float(np.mean(bfac)) if bfac else None


def main():
    var = load_variants()
    ddg = load_ddg()
    plddt = {f: mean_plddt(f) for f in sorted({r[0] for r in ddg})}

    with TAB.open("w") as o:
        o.write("# Lead GAME enzyme ΔΔG — macrocarpon-branch substitutions on the "
                "aethiopicum WT AlphaFold scaffold, two structure-based predictors\n")
        o.write("# ddg_thermompnn kcal/mol (>0 destabilising, stability-supervised); "
                "pmpnn_destab nats (>0 disfavoured, stability-unsupervised)\n")
        o.write(f"# both_destab=1 -> ThermoMPNN >= {DDG_KCAL} AND ProteinMPNN >= "
                f"{PMPNN_LLR}. mean_plddt = fold confidence of the WT scaffold\n")
        o.write("family\tmutation\tgrantham\twild_conserved\tddg_thermompnn\t"
                "pmpnn_destab\tboth_destab\tmean_plddt\n")
        for fam, mut, dt, dp, both in sorted(ddg, key=lambda r: (r[0], r[1])):
            g, cons = var.get((fam, mut), ("NA", "NA"))
            dts = f"{dt:.2f}" if dt is not None else "NA"
            dps = f"{dp:.2f}" if dp is not None else "NA"
            pl = plddt.get(fam)
            pls = f"{pl:.1f}" if pl is not None else "NA"
            o.write(f"{fam}\t{mut}\t{g}\t{cons}\t{dts}\t{dps}\t{both}\t{pls}\n")

    # figure: predictor agreement scatter + per-family fold confidence
    PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="left")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.0),
                                   gridspec_kw={"width_ratios": [2.1, 1]})
    fams = sorted({r[0] for r in ddg})
    markers = {f: m for f, m in zip(fams, ["o", "s", "^", "D", "v", "P"])}
    n_both = 0
    for fam, mut, dt, dp, both in ddg:
        if dt is None or dp is None:
            continue
        col = C_BOTH if both else (C_ONE if (dt >= DDG_KCAL or dp >= PMPNN_LLR)
                                   else C_NONE)
        ax1.scatter(dt, dp, s=34, marker=markers[fam], color=col,
                    edgecolors="black", lw=0.4, alpha=0.9)
        if both:
            n_both += 1
            ax1.annotate(f"{fam} {mut}", (dt, dp), textcoords="offset points",
                         xytext=(5, 4), fontsize=6, color=C_BOTH)
    ax1.axvline(DDG_KCAL, color="#666", ls="--", lw=0.8)
    ax1.axhline(PMPNN_LLR, color="#666", ls="--", lw=0.8)
    ax1.axvline(0, color="#ccc", lw=0.6); ax1.axhline(0, color="#ccc", lw=0.6)
    ax1.set_xlabel("ThermoMPNN ΔΔG (kcal/mol, >0 destabilising)")
    ax1.set_ylabel("ProteinMPNN zero-shot (−LLR, >0 disfavoured)")
    # Panel title dropped -> caption; both axis labels and the threshold lines say
    # what the scatter means.
    ax1.text(-0.10, 1.06, "a", transform=ax1.transAxes, **PANEL_KW)
    fam_handles = [plt.Line2D([], [], marker=markers[f], color="w",
                              markerfacecolor="#555", markeredgecolor="black",
                              markersize=6, label=f) for f in fams]
    cat_handles = [
        plt.Line2D([], [], marker="o", color="w", markerfacecolor=C_BOTH,
                   markeredgecolor="black", markersize=6, label="both destabilising"),
        plt.Line2D([], [], marker="o", color="w", markerfacecolor=C_ONE,
                   markeredgecolor="black", markersize=6, label="one predictor"),
        plt.Line2D([], [], marker="o", color="w", markerfacecolor=C_NONE,
                   markeredgecolor="black", markersize=6, label="neither"),
    ]
    ax1.legend(handles=fam_handles + cat_handles, frameon=False, loc="upper left",
               ncol=2, fontsize=6)

    x = np.arange(len(fams))
    pl = [plddt[f] or 0 for f in fams]
    ax2.bar(x, pl, color="#2e6b8f", edgecolor="black", lw=0.4)
    ax2.axhline(70, color="#b3402a", ls="--", lw=0.8, label="pLDDT 70")
    ax2.set_xticks(x); ax2.set_xticklabels(fams, rotation=45, ha="right")
    ax2.set_ylabel("mean CA pLDDT")
    ax2.set_ylim(0, 100)
    # Panel title dropped -> caption; y-label + the pLDDT-70 line carry the meaning.
    # Figure suptitle likewise moves to the caption.
    ax2.text(-0.18, 1.06, "b", transform=ax2.transAxes, **PANEL_KW)
    ax2.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}.{ext}", bbox_inches="tight")
    plt.close(fig)

    total = sum(1 for r in ddg if r[2] is not None and r[3] is not None)
    print(f"scored substitutions (both predictors): {total}")
    print(f"confident (both destabilising): {n_both} -> "
          f"{[f'{r[0]} {r[1]}' for r in ddg if r[4] == 1]}")
    print("mean pLDDT:", {f: round(plddt[f], 1) for f in fams if plddt[f]})
    print(f"wrote {TAB}")


if __name__ == "__main__":
    main()
