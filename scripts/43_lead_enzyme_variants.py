#!/usr/bin/env python
"""Paper 1 — structural-consequence prep for lead GAME enzymes (macrocarpon route).

The focal aethiopicum domestication is coding-invariant at GAME (README 13), so the
only domestication-associated amino-acid substitutions available for a structural
(delta-delta-G) analysis lie on the independent macrocarpon branch. This script:

  (1) extracts every macrocarpon-branch substitution at each GAME family from the
      Fitch reconstruction (macrocarpon residue vs the reconstructed ancestor, which
      equals the aethiopicum/wild state given aeth == anguivi);
  (2) maps each to the WILD-TYPE (aethiopicum) ungapped residue position and scores
      physicochemical severity (Grantham distance) and whether the wild-type residue
      is conserved across BOTH wild taxa (anguivi + torvum) — a conserved-site change
      is the more likely to matter functionally;
  (3) writes the per-enzyme WT scaffold FASTA and a predictor-ready mutation list
      (`<WT><pos><MUT>`), which the cluster AlphaFold + delta-delta-G job consumes.

This is the fully-local, no-GPU first pass (structural context at the sequence level).
The folding-energy delta-delta-G itself runs on the cluster (README 14 / cluster jobs).

Inputs:
  results/game_selection/_pathway/<FAM>/<FAM>.pep.aln.faa   protein ortholog alignments
Outputs:
  results/tables/Table_P1_lead_enzyme_variants.tsv          per-substitution table
  results/source_data/leadenz/<FAM>.WT.fasta                aethiopicum WT scaffold
  results/source_data/leadenz/<FAM>.mutations.txt           predictor-ready mutations
  results/source_data/leadenz/fold_targets.txt              enzymes to fold (top burden)
  results/figures/Fig_P1_lead_enzyme_variants.{pdf,png}
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
SELDIR = ROOT / "results/game_selection/_pathway"
OUTDIR = ROOT / "results/source_data/leadenz"
TAB = ROOT / "results/tables/Table_P1_lead_enzyme_variants.tsv"
FIG = ROOT / "results/figures/Fig_P1_lead_enzyme_variants"

FAMILIES = ["GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11", "GAME18",
            "SGT1", "SGT2", "SGT3"]
N_FOLD_TARGETS = 4          # fold the top-N enzymes by macrocarpon substitution burden
AA = set("ACDEFGHIKLMNPQRSTVWY")

# Grantham (1974) composition / polarity / volume, and the distance constant.
_GRANTHAM = {
    "A": (0.00, 8.1, 31), "R": (0.65, 10.5, 124), "N": (1.33, 11.6, 56),
    "D": (1.38, 13.0, 54), "C": (2.75, 5.5, 55), "Q": (0.89, 10.5, 85),
    "E": (0.92, 12.3, 83), "G": (0.74, 9.0, 3), "H": (0.58, 10.4, 96),
    "I": (0.00, 5.2, 111), "L": (0.00, 4.9, 111), "K": (0.33, 11.3, 119),
    "M": (0.00, 5.7, 105), "F": (0.00, 5.0, 132), "P": (0.39, 8.0, 32.5),
    "S": (1.42, 9.2, 32), "T": (0.71, 8.6, 61), "W": (0.13, 5.4, 170),
    "Y": (0.20, 6.2, 136), "V": (0.00, 5.9, 84),
}
_A, _B, _G, _K = 1.833, 0.1018, 0.000399, 50.723
C_CONS = "#b3402a"
C_VAR = "#8a97a4"

# Paper 1 font override (Benjamin, 2026-10-12): Times New Roman 10 pt, serif.
plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150,
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
})


def grantham(a, b):
    ca, pa, va = _GRANTHAM[a]; cb, pb, vb = _GRANTHAM[b]
    return _K * (_A * (ca - cb) ** 2 + _B * (pa - pb) ** 2
                 + _G * (va - vb) ** 2) ** 0.5


def read_aln(path):
    seqs, name = {}, None
    for ln in path.read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:].strip().split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def fitch(sets):
    inter = set.intersection(*sets)
    return inter if inter else set.union(*sets)


def mac_substitutions(seqs):
    """Return WT (aethiopicum) ungapped sequence and list of macrocarpon-branch
    substitutions: (wt_pos_1based, wt_res, mut_res, wild_conserved)."""
    A = seqs["aethiopicum"]; N = seqs["anguivi"]; M = seqs["macrocarpon"]
    T = seqs.get("torvum"); has_out = T is not None
    wt = A.replace("-", "")
    subs = []
    aeth_pos = 0
    for i in range(len(A)):
        a, n, m = A[i], N[i], M[i]; t = T[i] if has_out else None
        if a in AA:
            aeth_pos += 1                       # 1-based residue index in WT scaffold
        res = [a, n, m] + ([t] if has_out else [])
        if any(x not in AA for x in res):
            continue
        if has_out:
            s_n1 = fitch([{a}, {n}])
            s_n2 = fitch([s_n1, {m}])
            s_root = fitch([s_n2, {t}])
            root = t if t in s_root else min(s_root)
            anc2 = root if root in s_n2 else min(s_n2)
        else:
            anc2 = min(fitch([{a}, {n}, {m}]))
        if m != anc2:                           # substitution on macrocarpon branch
            wild_conserved = (a == n) and (not has_out or a == t)
            subs.append((aeth_pos, anc2, m, int(wild_conserved)))
    return wt, subs, has_out


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    rows = []           # (fam, pos, wt, mut, grantham, wild_conserved)
    burden = {}
    wt_of = {}
    for fam in FAMILIES:
        aln = SELDIR / fam / f"{fam}.pep.aln.faa"
        if not aln.exists():
            continue
        wt, subs, has_out = mac_substitutions(read_aln(aln))
        wt_of[fam] = wt
        burden[fam] = len(subs)
        for (pos, wtr, mut, cons) in subs:
            rows.append((fam, pos, wtr, mut, grantham(wtr, mut), cons))

    # per-enzyme WT scaffold + mutation list (only enzymes that carry substitutions)
    for fam in FAMILIES:
        subs = [r for r in rows if r[0] == fam]
        if not subs:
            continue
        (OUTDIR / f"{fam}.WT.fasta").write_text(
            f">{fam}_aethiopicum_WT\n{wt_of[fam]}\n")
        (OUTDIR / f"{fam}.mutations.txt").write_text(
            "".join(f"{r[2]}{r[1]}{r[3]}\n" for r in subs))

    # fold targets = top-N by macrocarpon substitution burden
    targets = sorted((f for f in burden if burden[f] > 0),
                     key=lambda f: -burden[f])[:N_FOLD_TARGETS]
    (OUTDIR / "fold_targets.txt").write_text("\n".join(targets) + "\n")

    # table
    with TAB.open("w") as o:
        o.write("# Lead GAME enzyme variants — macrocarpon-branch substitutions on "
                "the aethiopicum WT scaffold (delta-delta-G targets)\n")
        o.write("# WT scaffold = aethiopicum protein (== ancestral; aeth==anguivi). "
                "wild_conserved=1 -> WT residue shared by anguivi AND torvum\n")
        o.write(f"# fold targets (top {N_FOLD_TARGETS} by burden): "
                f"{', '.join(targets)}\n")
        o.write("family\twt_pos\twt_res\tmut_res\tgrantham\twild_conserved\n")
        for r in sorted(rows, key=lambda x: (x[0], x[1])):
            o.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.1f}\t{r[5]}\n")

    # figure: per-enzyme substitution count + Grantham severity, split by conservation
    fams = [f for f in FAMILIES if burden.get(f, 0) > 0]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 3.8))
    x = np.arange(len(fams))
    cons_ct = [sum(1 for r in rows if r[0] == f and r[5] == 1) for f in fams]
    var_ct = [sum(1 for r in rows if r[0] == f and r[5] == 0) for f in fams]
    ax1.bar(x, cons_ct, color=C_CONS, edgecolor="black", lw=0.4,
            label="wild-conserved site")
    ax1.bar(x, var_ct, bottom=cons_ct, color=C_VAR, edgecolor="black", lw=0.4,
            label="wild-variable site")
    ax1.set_xticks(x); ax1.set_xticklabels(fams, rotation=45, ha="right")
    ax1.set_ylabel("macrocarpon-branch substitutions")
    # Panel title dropped -> caption; y-label + legend already describe the bars.
    ax1.text(-0.09, 1.12, "a", transform=ax1.transAxes,
             fontsize=11, fontweight="bold", va="top", ha="right")
    # mark the enzymes carried forward to AlphaFold ΔΔG (top-N by burden)
    for xi, f in enumerate(fams):
        if f in targets:
            ax1.scatter(xi, cons_ct[xi] + var_ct[xi] + 0.45, marker="v", s=28,
                        color="#2e6b8f", zorder=5, clip_on=False)
    tgt_handle = Line2D([0], [0], marker="v", color="w",
                        markerfacecolor="#2e6b8f", markersize=7,
                        label=f"AlphaFold ΔΔG target (top {N_FOLD_TARGETS} by burden)")
    h, _ = ax1.get_legend_handles_labels()
    ax1.legend(handles=h + [tgt_handle], frameon=False, loc="upper right",
               fontsize=6)

    # Grantham severity strip by enzyme, colored by conservation
    for xi, f in enumerate(fams):
        gs = [(r[4], r[5]) for r in rows if r[0] == f]
        for (g, c) in gs:
            jit = (np.random.RandomState(int(g * 100) + xi).rand() - 0.5) * 0.5
            ax2.scatter(xi + jit, g, s=18, color=C_CONS if c else C_VAR,
                        edgecolors="black", lw=0.3, alpha=0.85)
    ax2.axhline(100, color="#666", ls="--", lw=0.8,
                label="Grantham 100 (radical)")
    ax2.set_xticks(x); ax2.set_xticklabels(fams, rotation=45, ha="right")
    ax2.set_ylabel("Grantham distance (WT → macrocarpon)")
    # Panel title dropped -> caption; y-label + the Grantham-100 reference line
    # carry the meaning. Figure suptitle likewise moves to the caption.
    ax2.text(-0.09, 1.12, "b", transform=ax2.transAxes,
             fontsize=11, fontweight="bold", va="top", ha="right")
    ax2.legend(frameon=False, loc="upper right")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}.{ext}", bbox_inches="tight")
    plt.close(fig)

    # console
    print("macrocarpon substitution burden per family:",
          {f: burden[f] for f in fams})
    print("fold targets:", targets)
    ncons = sum(r[5] for r in rows); nrad = sum(1 for r in rows if r[4] >= 100)
    print(f"total substitutions={len(rows)}  wild-conserved={ncons}  "
          f"radical(Grantham>=100)={nrad}")
    print(f"wrote {TAB}")
    print(f"wrote WT scaffolds + mutation lists under {OUTDIR}")


if __name__ == "__main__":
    main()
