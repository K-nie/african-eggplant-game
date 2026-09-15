#!/usr/bin/env python
"""Paper 1 — proposed molecular-mechanism figure for the GAME/SGA pathway.

Draws the steroidal glycoalkaloid (SGA) biosynthetic pathway as an annotated node
graph and lays the two domestication routes side by side. Nothing here recomputes
statistics; it reads the frozen result tables and the reconstructed macrocarpon-
branch substitution lists, then renders the argument the manuscript makes:

  Route A  S. aethiopicum (fruit=Gilo, leaf=Shum): enzymes coding-invariant;
           organ allele-frequency shifts consistent with regulatory control.
  Route B  S. macrocarpon (independent domesticate): protein-coding substitutions
           accumulate in the lead enzymes.

Inputs:
  results/tables/Table3_GAME_inventory.tsv                 copies per species, class, enzyme
  results/tables/Table_P1_organ_contrast.tsv               gene F_ST_gs, max_delta, emp_p, bh_p
  results/game_selection/_pathway/perfamily_selection_summary.tsv   RELAX k, BUSTED p/q
  results/source_data/leadenz/<FAM>.mutations.txt          macrocarpon-branch aa substitutions

Outputs (results/figures/):
  Fig_P1_mechanism_A_pathway.{pdf,png}      annotated pathway + per-enzyme evidence strip
  Fig_P1_mechanism_B_routes.{pdf,png}       Route A (regulatory) vs Route B (coding)
  Fig_P1_mechanism_composite.{pdf,png}      stacked A over B
"""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Patch
from matplotlib.lines import Line2D

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
INV = ROOT / "results/tables/Table3_GAME_inventory.tsv"
ORG = ROOT / "results/tables/Table_P1_organ_contrast.tsv"
SEL = ROOT / "results/game_selection/_pathway/perfamily_selection_summary.tsv"
LEAD = ROOT / "results/source_data/leadenz"
FIGDIR = ROOT / "results/figures"

# organ palette carried over from script 41 (Gilo=fruit warm, Shum=leaf green)
C_GILO = "#c1442e"
C_SHUM = "#2e7d4f"
C_WILD = "#8a8a8a"
C_CODE = "#b5372a"   # Route B / coding-burden accent (red)
C_REG = "#2f6f9e"    # Route A / regulatory accent (blue)
C_NODE = "#f4f1ea"
C_EDGE = "#5b5648"
C_CROSS = "#d9a441"  # GAME4 crossover highlight

plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 9.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "figure.dpi": 150, "font.family": "DejaVu Sans",
})


def _rows(path, comment="#"):
    out = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(comment):
                continue
            ln = ln.rstrip("\n")
            if ln:
                out.append(ln.split("\t"))
    hdr = out[0]
    return [dict(zip(hdr, r)) for r in out[1:]]


def load_data():
    inv = {r["gene"]: r for r in _rows(INV)}
    org = {r["gene"]: r for r in _rows(ORG)}
    sel = {r["family"]: r for r in _rows(SEL)}
    d = {}
    for gene, ir in inv.items():
        mfile = LEAD / f"{gene}.mutations.txt"
        muts = []
        if mfile.exists():
            muts = [x for x in mfile.read_text().split() if x.strip()]
        o = org.get(gene, {})
        s = sel.get(gene, {})

        def fnum(dd, k):
            v = dd.get(k)
            return float(v) if v not in (None, "", "NA") else np.nan

        d[gene] = {
            "class": ir["class"],
            "enzyme": ir["enzyme"],
            "copies": (int(ir["aethiopicum"]), int(ir["anguivi"]),
                       int(ir["macrocarpon"]), int(ir["torvum"])),
            "n_aa_macro": len(muts) if ir["macrocarpon"] != "0" else np.nan,
            "muts": muts,
            "fst_gs": fnum(o, "gene_fst_gs"),
            "max_delta": fnum(o, "max_delta"),
            "n_above": int(o["n_snp_above_floor"]) if o.get("n_snp_above_floor") else 0,
            "emp_p": fnum(o, "emp_p"),
            "bh_p": fnum(o, "bh_p"),
            "relax_k": fnum(s, "relax_k"),
            "busted_p": fnum(s, "busted_p"),
            "busted_q": fnum(s, "busted_q_BH"),
        }
    return d


# ---- pathway layout: tiers (intra-tier order is NOT a mechanistic claim) --------
# backbone oxidation -> aglycone -> glycosylation -> SGAs; SGT branch = sterol GTs
BACKBONE = ["GAME7", "GAME6", "GAME11", "GAME4"]
GLYCO = ["GAME1", "GAME17", "GAME18", "GAME2"]
STEROL = ["SGT1", "SGT2", "SGT3"]


def draw_node(ax, x, y, w, h, gene, dat, cross=False):
    face = C_CROSS if cross else C_NODE
    lw = 2.2 if cross else 1.0
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.02",
                         fc=face, ec=C_EDGE, lw=lw, zorder=3,
                         mutation_aspect=0.6)
    ax.add_patch(box)
    ax.text(x + w / 2, y + h * 0.76, gene, ha="center", va="center",
            fontsize=8.8, fontweight="bold", zorder=4)
    ax.text(x + w / 2, y + h * 0.54, dat["enzyme"], ha="center", va="center",
            fontsize=5.2, color="#4a4a4a", zorder=4)

    # copy-number-variation corner badge (expansion or loss across the 4 genomes)
    if len(set(dat["copies"])) > 1:
        ax.add_patch(plt.Circle((x + w - 0.008, y + h - 0.012), 0.006,
                     fc="#8a5a1a", ec="white", lw=0.5, zorder=6))

    # evidence strip: 3 cells (macro aa | organ Δ | selection)
    cw = w / 3.0
    cy = y + h * 0.05
    ch = h * 0.33

    # cell 1: macrocarpon aa substitutions (Route B signal) — red ramp
    if np.isnan(dat["n_aa_macro"]):
        _cell(ax, x, cy, cw, ch, "—", "#eceae6", fs=6, txt="#999")
    else:
        n = int(dat["n_aa_macro"])
        shade = _ramp(n, 0, 14, "#fbeae7", C_CODE)
        _cell(ax, x, cy, cw, ch, f"{n} aa", shade,
              fs=6.0, txt="white" if n >= 7 else "#5a1a12", bold=True)

    # cell 2: organ contrast max_delta (Route A signal) — blue ramp
    md = dat["max_delta"]
    if np.isnan(md):
        _cell(ax, x + cw, cy, cw, ch, "—", "#eceae6", fs=6, txt="#999")
    else:
        shade = _ramp(md, 0.10, 0.70, "#e9f0f6", C_REG)
        star = "*" if (not np.isnan(dat["emp_p"]) and dat["emp_p"] < 0.10) else ""
        _cell(ax, x + cw, cy, cw, ch, f"Δ{md:.2f}{star}", shade,
              fs=5.6, txt="white" if md >= 0.45 else "#123", bold=True)

    # cell 3: selection — shaded if nominal BUSTED p<0.05, else open; show k
    k = dat["relax_k"]
    bp = dat["busted_p"]
    if np.isnan(k):
        _cell(ax, x + 2 * cw, cy, cw, ch, "—", "#eceae6", fs=6, txt="#999")
    else:
        sig = (not np.isnan(bp)) and bp < 0.05
        _cell(ax, x + 2 * cw, cy, cw, ch, f"k{k:.1f}",
              "#f6e2c9" if sig else "#eef0ec",
              fs=5.4, txt="#7a4a10" if sig else "#555", bold=sig)


def _cell(ax, x, y, w, h, s, fc, fs=6, txt="#222", bold=False):
    ax.add_patch(Rectangle((x + 0.004, y), w - 0.008, h, fc=fc, ec="#cfc9bb",
                           lw=0.4, zorder=4))
    ax.text(x + w / 2, y + h / 2, s, ha="center", va="center", fontsize=fs,
            color=txt, zorder=5, fontweight="bold" if bold else "normal")


def _ramp(v, lo, hi, c0, c1):
    if np.isnan(v):
        return "#eceae6"
    t = max(0.0, min(1.0, (v - lo) / (hi - lo)))
    import matplotlib.colors as mc
    a = np.array(mc.to_rgb(c0))
    b = np.array(mc.to_rgb(c1))
    return mc.to_hex(a + (b - a) * t)


def _metabolite(ax, x, y, label, sub=""):
    ax.add_patch(FancyBboxPatch((x, y), 0.11, 0.14,
                 boxstyle="round,pad=0.004,rounding_size=0.03",
                 fc="#eef4ee", ec="#3d6b47", lw=1.2, zorder=3, mutation_aspect=0.6))
    ax.text(x + 0.055, y + 0.09, label, ha="center", va="center",
            fontsize=6.6, fontweight="bold", color="#274d2f", zorder=4)
    if sub:
        ax.text(x + 0.055, y + 0.04, sub, ha="center", va="center",
                fontsize=4.8, color="#3d6b47", zorder=4)


def _arrow(ax, x0, y0, x1, y1, color="#6b6455", lw=1.4, ls="-"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                 mutation_scale=11, lw=lw, color=color, ls=ls, zorder=2,
                 shrinkA=1, shrinkB=1))


def panel_pathway(ax, D):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("A  Steroidal glycoalkaloid pathway — per-enzyme evidence across four genomes",
                 loc="left", fontsize=10, fontweight="bold")

    nw, nh = 0.108, 0.175
    yb = 0.735         # backbone tier
    yg = 0.435         # glycosylation tier
    ys = 0.135         # sterol-glucosylation tier
    ymid = lambda yy: yy + nh / 2

    # tier labels
    ax.text(0.012, yb + nh + 0.028, "Backbone oxidation (P450 / dioxygenase)",
            fontsize=7.4, style="italic", color="#555")
    ax.text(0.012, yg + nh + 0.028, "Glycosylation (decorating GTs)",
            fontsize=7.4, style="italic", color="#555")
    ax.text(0.012, ys + nh + 0.028, "Sterol glucosylation (SGTs)",
            fontsize=7.4, style="italic", color="#555")

    # backbone tier
    _metabolite(ax, 0.005, yb + 0.02, "Cholesterol")
    xs_back = np.linspace(0.155, 0.155 + 0.132 * (len(BACKBONE) - 1), len(BACKBONE))
    for i, g in enumerate(BACKBONE):
        draw_node(ax, xs_back[i], yb, nw, nh, g, D[g], cross=(g == "GAME4"))
    _metabolite(ax, xs_back[-1] + 0.128, yb + 0.02, "Solasodine", "(aglycone)")

    # glyco tier
    xs_gly = np.linspace(0.155, 0.155 + 0.132 * (len(GLYCO) - 1), len(GLYCO))
    for i, g in enumerate(GLYCO):
        draw_node(ax, xs_gly[i], yg, nw, nh, g, D[g])
    _metabolite(ax, xs_gly[-1] + 0.128, yg + 0.02, "α-Solasonine", "α-solamargine")

    # sterol tier
    xs_st = np.linspace(0.155, 0.155 + 0.132 * (len(STEROL) - 1), len(STEROL))
    for i, g in enumerate(STEROL):
        draw_node(ax, xs_st[i], ys, nw, nh, g, D[g])
    _metabolite(ax, 0.005, ys + 0.02, "Sterols")
    _metabolite(ax, xs_st[-1] + 0.128, ys + 0.02, "Steryl", "glycosides")

    # flow arrows
    _arrow(ax, 0.117, ymid(yb), 0.153, ymid(yb))
    for i in range(len(BACKBONE) - 1):
        _arrow(ax, xs_back[i] + nw, ymid(yb), xs_back[i + 1], ymid(yb))
    _arrow(ax, xs_back[-1] + nw, ymid(yb), xs_back[-1] + 0.126, ymid(yb))
    # aglycone feeds glycosylation tier (down-left connector)
    _arrow(ax, xs_back[-1] + 0.183, yb, 0.155 + nw / 2, yg + nh,
           ls="--", color="#8a8478", lw=1.1)
    for i in range(len(GLYCO) - 1):
        _arrow(ax, xs_gly[i] + nw, ymid(yg), xs_gly[i + 1], ymid(yg))
    _arrow(ax, xs_gly[-1] + nw, ymid(yg), xs_gly[-1] + 0.126, ymid(yg))
    # sterol branch
    _arrow(ax, 0.117, ymid(ys), 0.153, ymid(ys))
    for i in range(len(STEROL) - 1):
        _arrow(ax, xs_st[i] + nw, ymid(ys), xs_st[i + 1], ymid(ys))
    _arrow(ax, xs_st[-1] + nw, ymid(ys), xs_st[-1] + 0.126, ymid(ys))

    # evidence-strip legend — bottom-right empty band
    lx, ly = 0.70, 0.10
    ax.add_patch(FancyBboxPatch((lx - 0.02, ly - 0.03), 0.315, 0.235,
                 boxstyle="round,pad=0.004,rounding_size=0.01", fc="#fbfaf6",
                 ec="#d8d2c4", lw=0.8, mutation_aspect=0.5, zorder=1))
    ax.text(lx, ly + 0.168, "Per-enzyme evidence strip", fontsize=7.4,
            fontweight="bold")
    strip = [("n aa", "S. macrocarpon-branch substitutions (coding)", "#f4b8ad"),
             ("Δ", "max Gilo/Shum allele-freq shift (* emp p<0.10)", "#9dc0dc"),
             ("k", "RELAX k; shaded if BUSTED p<0.05", "#f6e2c9")]
    for i, (lab, desc, col) in enumerate(strip):
        yy = ly + 0.126 - i * 0.040
        ax.add_patch(Rectangle((lx, yy), 0.030, 0.028, fc=col, ec="#cfc9bb", lw=0.5))
        ax.text(lx + 0.038, yy + 0.014, f"{lab}  {desc}", fontsize=5.9, va="center")
    ax.add_patch(plt.Circle((lx + 0.013, ly + 0.006), 0.006, fc="#8a5a1a",
                 ec="white", lw=0.5))
    ax.text(lx + 0.038, ly + 0.006, "copy-number change across the four genomes",
            fontsize=5.9, va="center")


def panel_routes(ax, D):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("B  Two molecular routes to a less-bitter edible organ",
                 loc="left", fontsize=10, fontweight="bold")

    ax.axvline(0.5, 0.02, 0.9, color="#ddd8cc", lw=1)

    # ---- Route A: regulatory (aethiopicum) ----
    ax.text(0.02, 0.92, "Route A · S. aethiopicum (dual domestication)",
            fontsize=8.6, fontweight="bold", color=C_REG)
    ax.text(0.02, 0.86, "Enzymes coding-invariant (0–2 aa); allele-frequency\n"
            "shifts consistent with expression change in the eaten organ.",
            fontsize=6.6, color="#333", va="top")
    # wild -> Gilo/Shum cartoon
    _metabolite(ax, 0.03, 0.60, "S. anguivi", "(wild)")
    ax.add_patch(FancyBboxPatch((0.20, 0.66), 0.10, 0.12,
                 boxstyle="round,pad=0.004,rounding_size=0.03", fc="#f7e3df",
                 ec=C_GILO, lw=1.2, mutation_aspect=0.6))
    ax.text(0.25, 0.72, "Gilo\n(fruit)", ha="center", va="center", fontsize=6.4,
            color=C_GILO, fontweight="bold")
    ax.add_patch(FancyBboxPatch((0.20, 0.50), 0.10, 0.12,
                 boxstyle="round,pad=0.004,rounding_size=0.03", fc="#e2efe7",
                 ec=C_SHUM, lw=1.2, mutation_aspect=0.6))
    ax.text(0.25, 0.56, "Shum\n(leaf)", ha="center", va="center", fontsize=6.4,
            color=C_SHUM, fontweight="bold")
    _arrow(ax, 0.135, 0.66, 0.198, 0.72, color=C_GILO)
    _arrow(ax, 0.135, 0.64, 0.198, 0.56, color=C_SHUM)

    # organ max_delta bars for families with signal
    fams = ["SGT2", "GAME1", "GAME4", "GAME11", "GAME2", "GAME17", "GAME6", "GAME7"]
    fams = [f for f in fams if not np.isnan(D[f]["max_delta"])]
    vals = [D[f]["max_delta"] for f in fams]
    y0, bh = 0.40, 0.028
    for i, (f, v) in enumerate(zip(fams, vals)):
        yy = y0 - i * 0.045
        sig = (not np.isnan(D[f]["emp_p"])) and D[f]["emp_p"] < 0.10
        ax.add_patch(Rectangle((0.16, yy), v * 0.30, bh, fc=C_REG,
                     alpha=0.85 if sig else 0.4, ec="none"))
        ax.text(0.15, yy + bh / 2, f, ha="right", va="center", fontsize=5.6)
        ax.text(0.16 + v * 0.30 + 0.004, yy + bh / 2, f"{v:.2f}{'*' if sig else ''}",
                ha="left", va="center", fontsize=5.2, color="#333")
    ax.text(0.16, 0.44, "max organ allele-freq shift (Δ)", fontsize=6,
            style="italic", color="#555")

    # ---- Route B: coding (macrocarpon) ----
    ax.text(0.52, 0.92, "Route B · S. macrocarpon (independent domestication)",
            fontsize=8.6, fontweight="bold", color=C_CODE)
    ax.text(0.52, 0.86, "Protein-coding substitutions accumulate on the\n"
            "macrocarpon branch, concentrated in the lead enzymes.",
            fontsize=6.6, color="#333", va="top")
    _metabolite(ax, 0.53, 0.60, "S. anguivi", "(wild)")
    ax.add_patch(FancyBboxPatch((0.70, 0.58), 0.11, 0.12,
                 boxstyle="round,pad=0.004,rounding_size=0.03", fc="#f7ded9",
                 ec=C_CODE, lw=1.2, mutation_aspect=0.6))
    ax.text(0.755, 0.64, "macrocarpon\n(leaf)", ha="center", va="center",
            fontsize=6.2, color=C_CODE, fontweight="bold")
    _arrow(ax, 0.635, 0.64, 0.698, 0.64, color=C_CODE)

    fams2 = sorted([g for g in D if not np.isnan(D[g]["n_aa_macro"])],
                   key=lambda g: -D[g]["n_aa_macro"])
    y0 = 0.40
    for i, f in enumerate(fams2):
        n = int(D[f]["n_aa_macro"])
        yy = y0 - i * 0.037
        ax.add_patch(Rectangle((0.66, yy), n * 0.018, 0.022, fc=C_CODE,
                     alpha=0.9 if n >= 7 else 0.55, ec="none"))
        ax.text(0.65, yy + 0.011, f, ha="right", va="center", fontsize=5.6)
        ax.text(0.66 + n * 0.018 + 0.004, yy + 0.011, str(n), ha="left",
                va="center", fontsize=5.2, color="#333")
    ax.text(0.66, 0.43, "S. macrocarpon-branch aa substitutions", fontsize=6,
            style="italic", color="#555")

    # crossover callout: GAME4
    ax.add_patch(FancyBboxPatch((0.30, 0.02), 0.40, 0.075,
                 boxstyle="round,pad=0.006,rounding_size=0.02", fc="#fbf3df",
                 ec=C_CROSS, lw=1.6, mutation_aspect=0.35))
    g4 = D["GAME4"]
    ax.text(0.5, 0.057, "GAME4 / CYP88B1 — the crossover node", ha="center",
            fontsize=7, fontweight="bold", color="#8a6410")
    ax.text(0.5, 0.028, f"heaviest macrocarpon coding burden ({int(g4['n_aa_macro'])} aa)  ·  "
            f"strong organ shift (Δ={g4['max_delta']:.2f})  ·  only nominal BUSTED signal "
            f"(p={g4['busted_p']:.3f}, q={g4['busted_q']:.2f})",
            ha="center", fontsize=5.6, color="#6a5010")


def save(fig, stem):
    FIGDIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGDIR / f"{stem}.{ext}", bbox_inches="tight",
                    dpi=300 if ext == "png" else None)
    plt.close(fig)


def main():
    D = load_data()

    fig, ax = plt.subplots(figsize=(11.0, 5.0))
    panel_pathway(ax, D)
    save(fig, "Fig_P1_mechanism_A_pathway")

    fig, ax = plt.subplots(figsize=(11.0, 4.6))
    panel_routes(ax, D)
    save(fig, "Fig_P1_mechanism_B_routes")

    fig, axes = plt.subplots(2, 1, figsize=(11.0, 9.4),
                             gridspec_kw={"height_ratios": [1.05, 1.0]})
    panel_pathway(axes[0], D)
    panel_routes(axes[1], D)
    fig.subplots_adjust(hspace=0.12)
    save(fig, "Fig_P1_mechanism_composite")

    print("wrote Fig_P1_mechanism_{A_pathway,B_routes,composite} to", FIGDIR)


if __name__ == "__main__":
    main()
