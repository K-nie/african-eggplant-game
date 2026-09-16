#!/usr/bin/env python
"""Paper 2 — Figure 2: NLR deleterious-load vs matched controls (RQ4).

Visualises the persisted outputs of scripts/33_nlr_load_metric.py. Nothing here
recomputes a statistic; it reads the aggregate/TOST summary and the per-gene load
table and renders the three views the load result supports:

  A  aggregate piN/piS (ratio-of-sums) for the NLR complement vs matched controls,
     with the percent excess annotated.
  B  theta = ln(rN) - ln(rC) with its 90% delete-one-block jackknife CI, drawn
     against the +/-0.10 TOST equivalence band; the interval clears the upper bound,
     so equivalence is rejected and load is significantly elevated.
  C  per-gene piN/piS distribution, NLR vs control (finite-ratio genes), showing the
     elevation is a distributional shift rather than a few outliers.

Inputs (results/nlr_load/):
  nlr_load_summary.json     aggregate rN, rC, theta, se, CI, TOST p, sesoi, counts
  nlr_load_per_gene.tsv     per-gene piN/piS + class (NLR/control/other)

Outputs (results/figures/):
  Fig2_nlr_load.{pdf,png,tiff}
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
LOAD = ROOT / "results/nlr_load"
SUMMARY = LOAD / "nlr_load_summary.json"
PERGENE = LOAD / "nlr_load_per_gene.tsv"
FIGDIR = ROOT / "results/figures"
STEM = "Fig2_nlr_load"

C_NLR = "#8c2d04"      # immune arsenal — warm/dark
C_CTRL = "#4a6d8c"     # matched controls — cool
C_BAND = "#cfd8dc"     # TOST equivalence band

plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150,
})


def load_summary():
    with SUMMARY.open() as fh:
        return json.load(fh)


def load_pergene():
    ratios = {"NLR": [], "control": []}
    with PERGENE.open() as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(hdr)}
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            cls = f[ci["gene_class"]]
            if cls not in ratios:
                continue
            try:
                r = float(f[ci["ratio"]])
            except ValueError:
                continue
            if math.isfinite(r):
                ratios[cls].append(r)
    return {k: np.array(v, float) for k, v in ratios.items()}


def fmt_p(p):
    if p is None or (isinstance(p, float) and not math.isfinite(p)):
        return "n/a"
    if p >= 0.999:
        return "1"
    if p < 1e-3:
        return f"{p:.0e}"
    return f"{p:.3g}"


def panel_A(ax, s):
    rN, rC = s["rN"], s["rC"]
    pct = 100.0 * (rN / rC - 1.0)
    bars = ax.bar([0, 1], [rN, rC], width=0.62,
                  color=[C_NLR, C_CTRL], edgecolor="black", linewidth=0.6)
    for x, v in zip([0, 1], [rN, rC]):
        ax.text(x, v + 0.012, f"{v:.3f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"NLR\n(n={s['n_nlr']})", f"matched controls\n(n={s['n_controls']})"])
    ax.set_ylabel(r"aggregate $\pi_N/\pi_S$ (ratio of sums)")
    ax.set_ylim(0, max(rN, rC) * 1.28)
    ax.set_title("A  Arsenal-wide load", loc="left", fontweight="bold")
    # bracket + percent excess
    y = max(rN, rC) * 1.15
    ax.plot([0, 0, 1, 1], [rN + 0.03, y, y, rC + 0.03], color="black", linewidth=0.7)
    ax.text(0.5, y + 0.005, f"+{pct:.0f}%", ha="center", va="bottom",
            fontsize=8, fontweight="bold")


def panel_B(ax, s):
    theta = s["theta"]
    lo, hi = s["ci90_lo"], s["ci90_hi"]
    sesoi = s["sesoi"]
    # TOST equivalence band
    ax.axvspan(-sesoi, sesoi, color=C_BAND, zorder=0)
    ax.axvline(0, color="#888888", linewidth=0.7, linestyle="--", zorder=1)
    ax.axvline(sesoi, color="#607d8b", linewidth=0.8, zorder=1)
    ax.axvline(-sesoi, color="#607d8b", linewidth=0.8, zorder=1)
    # theta point + 90% CI
    ax.errorbar([theta], [0], xerr=[[theta - lo], [hi - theta]], fmt="o",
                color=C_NLR, ecolor=C_NLR, elinewidth=1.6, capsize=4,
                markersize=6, zorder=3)
    ax.text(theta, 0.16, r"$\theta$ = " + f"{theta:+.3f}", ha="center",
            va="bottom", fontsize=8, fontweight="bold")
    ax.text(theta, -0.2, f"90% CI [{lo:+.3f}, {hi:+.3f}]", ha="center",
            va="top", fontsize=7)
    ax.text(sesoi, 0.42, "  equivalence bound\n  +0.10", ha="left", va="top",
            fontsize=6.8, color="#37474f")
    verdict = ("NOT equivalent" if s.get("equivalent") is False else
               "equivalent" if s.get("equivalent") else "undefined")
    ax.text(0.02, 0.97, f"TOST p = {fmt_p(s['tost_p'])}\n{verdict}: load elevated",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#bbbbbb", lw=0.6))
    ax.set_yticks([])
    ax.set_ylim(-0.6, 0.7)
    xr = max(abs(lo), abs(hi), sesoi) * 1.25
    ax.set_xlim(-xr, xr)
    ax.set_xlabel(r"$\theta = \ln(r_N) - \ln(r_C)$  (log $\pi_N/\pi_S$ ratio)")
    ax.set_title("B  Equivalence test", loc="left", fontweight="bold")


def panel_C(ax, ratios, s):
    nlr = ratios["NLR"]
    ctrl = ratios["control"]
    # clip extreme per-gene ratios for display only (a few genes with tiny piS
    # blow up the ratio); note the clip in the axis label.
    cap = np.nanpercentile(np.concatenate([nlr, ctrl]), 97.5)
    cap = float(np.ceil(cap * 2) / 2) if math.isfinite(cap) else 3.0
    data = [np.clip(nlr, 0, cap), np.clip(ctrl, 0, cap)]
    parts = ax.violinplot(data, positions=[0, 1], widths=0.8,
                          showmedians=False, showextrema=False)
    for pc, col in zip(parts["bodies"], [C_NLR, C_CTRL]):
        pc.set_facecolor(col); pc.set_alpha(0.35); pc.set_edgecolor(col)
    bp = ax.boxplot(data, positions=[0, 1], widths=0.18, showfliers=False,
                    patch_artist=True, medianprops=dict(color="black", linewidth=1.2))
    for patch, col in zip(bp["boxes"], [C_NLR, C_CTRL]):
        patch.set_facecolor("white"); patch.set_edgecolor(col)
    for x, arr, col in zip([0, 1], [nlr, ctrl], [C_NLR, C_CTRL]):
        med = np.median(arr)
        ax.text(x, cap * 1.02, f"med {med:.2f}", ha="center", va="bottom",
                fontsize=7, color=col)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"NLR\n(n={len(nlr)})", f"control\n(n={len(ctrl)})"])
    ax.set_ylabel(rf"per-gene $\pi_N/\pi_S$ (clipped at {cap:.1f})")
    ax.set_ylim(0, cap * 1.12)
    ax.set_title("C  Per-gene distribution", loc="left", fontweight="bold")


def main():
    if not SUMMARY.exists() or not PERGENE.exists():
        raise SystemExit(f"missing load outputs in {LOAD} — run scripts/33_nlr_load_metric.py "
                         f"--sesoi 0.1 --outdir results/nlr_load first")
    s = load_summary()
    ratios = load_pergene()
    FIGDIR.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 3, figsize=(9.4, 3.3),
                             gridspec_kw=dict(width_ratios=[1.0, 1.35, 1.0]))
    panel_A(axes[0], s)
    panel_B(axes[1], s)
    panel_C(axes[2], ratios, s)
    fig.tight_layout(w_pad=1.6)

    for ext in ("pdf", "png", "tiff"):
        out = FIGDIR / f"{STEM}.{ext}"
        fig.savefig(out, bbox_inches="tight", dpi=(600 if ext == "tiff" else 300))
        print(f"[write] {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
