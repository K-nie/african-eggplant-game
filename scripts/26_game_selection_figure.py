#!/usr/bin/env python
"""Figure: GAME/SGT pathway selection battery, three layers on one page.

Panel A  per-family RELAX + BUSTED (10 families) as -log10 p. The only marker
         past the alpha = 0.05 line is GAME4 BUSTED (p = 0.0125), and it fails
         BH-FDR (q = 0.12), so it is annotated as non-significant after correction.
Panel B  the ortholog-clean per-subtree scan (11 subtrees) as -log10 p for RELAX
         and BUSTED. aBSREL (foreground-free) flagged three branches in total,
         all on S. macrocarpon -- which under the corrected 2026-10-09 foreground
         is a DOMESTICATED tip, so the per-branch episodic-selection localisation
         now falls on a domesticate (GAME1_sub01, GAME4_sub01, GAME6_sub01).
Panel C  per-branch MG94xREV dN/dS on the torvum-MATCHED supermatrix (the four families that
         carry real S. torvum data: GAME1, GAME11, GAME2, GAME6), MLE + 95% likelihood-profile
         CI: S. torvum (wild), S. macrocarpon, and Node1 (aeth+ang ancestor) — all estimated on
         the SAME genes, so the branches are directly comparable (README 30). The S. aethiopicum
         and S. anguivi terminal branches carry ~0 substitutions, so omega is not estimable
         (noted in-panel). All estimable branches sit well below omega = 1.
Values are read straight from perfamily_selection_summary.tsv,
subtree_selection_summary.tsv and pathway.RELAX.json -- no hand-entered numbers.
"""
from pathlib import Path
import csv, json, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
PW = ROOT / "results" / "game_selection" / "_pathway"
FIG = ROOT / "results" / "figures"
SRC = ROOT / "results" / "source_data"

ALPHA = 0.05
NLA = -math.log10(ALPHA)                     # alpha line on the -log10 axis
C_RELAX = "#6A51A3"                           # purple
C_BUSTED = "#D95F02"                          # orange
C_MAC = "#E69F00"                             # Okabe-Ito macrocarpon (aBSREL hits)
C_TEST = "#0072B2"                            # domesticated bar
C_REF = "#E69F00"                             # wild bar
PFLOOR = 1e-3                                 # clamp so p=1 -> 0, keeps axis finite


def nlp(p):
    return -math.log10(max(float(p), PFLOOR))


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


perfam = read_tsv(PW / "perfamily_selection_summary.tsv")
subt = read_tsv(PW / "subtree_selection_summary.tsv")

# global dN/dS from the RELAX MG94 fit
mg = json.load(open(PW / "pathway.RELAX.json"))["fits"][
    "MG94xREV with separate rates for branch sets"]["Rate Distributions"]
dnds_test = mg["non-synonymous/synonymous rate ratio for *Test*"][0][0]
dnds_ref = mg["non-synonymous/synonymous rate ratio for *Reference*"][0][0]

# per-branch MG94xREV dN/dS (FitMG94.bf local fit, GAME families only) for panel C.
# Replaces the old pooled domesticated-vs-wild bars (which no longer match the per-branch text).
PWG = ROOT / "results" / "game_selection" / "_pathway_GAMEonly"
def _load_perbranch(path):
    ba = json.load(open(path))["branch attributes"]["0"]
    out = {}
    for br, att in ba.items():
        ci = att.get("Confidence Intervals", {})
        out[br] = (ci.get("MLE"), ci.get("LB"), ci.get("UB"))
    return out
pb_all = _load_perbranch(PWG / "GAMEonly.FitMG94.local.json")
pb_no4 = _load_perbranch(PWG / "GAMEnoGAME4.FitMG94.local.json")
# torvum-matched fit: the 4 families that carry real S. torvum data (GAME1/11/2/6), so S. torvum,
# S. macrocarpon and Node1 are all estimated on the SAME genes (the comparable fit; README 30).
pb_match = _load_perbranch(PWG / "torvum_matched.FitMG94.local.json")

FAM_ORDER = ["GAME1", "GAME2", "GAME4", "GAME6", "GAME7",
             "GAME11", "GAME18", "SGT1", "SGT2", "SGT3"]
perfam.sort(key=lambda r: FAM_ORDER.index(r["family"]))

# ---------- source data ----------
SRC.mkdir(exist_ok=True)
with open(SRC / "Fig10_selection_summary.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["layer", "unit", "relax_p", "relax_k", "busted_p",
                "busted_q_BH", "absrel_positive", "absrel_dom_hits"])
    for r in perfam:
        w.writerow(["per_family", r["family"], r["relax_p"], r["relax_k"],
                    r["busted_p"], r["busted_q_BH"], "", ""])
    for r in subt:
        w.writerow(["subtree", r["subtree"], r["relax_p"], r["relax_k"],
                    r["busted_p"], "", r["absrel_positive"], r["absrel_dom_hits"]])
    w.writerow(["perbranch_dnds", "header: unit = mle (LB-UB); torvum_matched = GAME1/11/2/6 (same gene set)", "", "", "", "", "", ""])
    for lab, d in (("torvum_matched", pb_match["torvum"]),
                   ("macrocarpon_matched", pb_match["macrocarpon"]),
                   ("Node1_matched", pb_match["Node1"]),
                   ("macrocarpon_GAMEonly", pb_all["macrocarpon"]),
                   ("macrocarpon_noGAME4", pb_no4["macrocarpon"])):
        m, lb, ub = d
        w.writerow(["perbranch_dnds", lab,
                    ("not_estimable" if (m is None or m == 0 or m > 50) else f"{m:.4f}"),
                    ("" if lb is None else f"{lb:.4f}"),
                    ("" if ub is None else f"{ub:.4f}"), "", "", ""])

# ---------- figure ----------
fig = plt.figure(figsize=(7.4, 5.4))
axA = fig.add_axes([0.16, 0.60, 0.52, 0.33])
axB = fig.add_axes([0.16, 0.10, 0.52, 0.38])
axC = fig.add_axes([0.80, 0.10, 0.165, 0.83])
OFF = 0.16   # vertical split of the two tests within a row

# panel-letter styling (global rule: lowercase bold, top-left, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="left")


XMAX = 2.15   # x-axis cap; points past this are a boundary-k blow-up (clamped + flagged)


def dot_panel(ax, rows, labels, get_relax, get_busted, title):
    n = len(rows)
    ys = list(range(n))[::-1]                # first row at top
    for y, r in zip(ys, rows):
        rp, bp = get_relax(r), get_busted(r)
        xr, xb = nlp(rp), nlp(bp)
        ax.plot([0, max(min(xr, XMAX), min(xb, XMAX), NLA + 0.3)], [y, y],
                color="#E8E8E8", lw=0.8, zorder=0)
        # points past XMAX are drawn clamped at the edge with a '>' to mark
        # them off-scale (an unstable boundary-k blow-up, not a reliable hit).
        ax.scatter(min(xr, XMAX), y + OFF, s=34, color=C_RELAX, zorder=3,
                   marker=(">" if xr > XMAX else "o"),
                   edgecolor="white", linewidth=0.5)
        ax.scatter(min(xb, XMAX), y - OFF, s=34, color=C_BUSTED, zorder=3,
                   marker=(">" if xb > XMAX else "o"),
                   edgecolor="white", linewidth=0.5)
    ax.axvline(NLA, color="#B22222", ls="--", lw=1.0, zorder=1)
    ax.text(NLA, n - 0.35, "  p = 0.05", color="#B22222", fontsize=6.5,
            va="top", ha="left")
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlim(-0.05, XMAX)
    ax.set_xlabel(r"$-\log_{10}\,p$", fontsize=8)
    ax.tick_params(axis="x", labelsize=6.8)
    for s in ("right", "top"):
        ax.spines[s].set_visible(False)
    # No in-panel title (global rule: the caption carries the title; only the
    # bold panel letter labels the panel). `title` arg retained but unused.
    return ys


# --- Panel A: per-family battery ---
ysA = dot_panel(axA, perfam, [r["family"] for r in perfam],
                lambda r: r["relax_p"], lambda r: r["busted_p"],
                "Per-family battery (RELAX + BUSTED)")
fig.text(0.05, 0.965, "a", **PANEL_KW)
# annotate the one nominal hit: GAME4 BUSTED
g4 = next(r for r in perfam if r["family"] == "GAME4")
yg4 = ysA[[r["family"] for r in perfam].index("GAME4")]
axA.annotate(f"GAME4 BUSTED p = {float(g4['busted_p']):.3g}\nn.s. after FDR (q = {float(g4['busted_q_BH']):.2f})",
             xy=(nlp(g4["busted_p"]), yg4 - OFF), xytext=(1.55, yg4 - 1.4),
             fontsize=6.2, color="#333333", ha="left", va="center",
             arrowprops=dict(arrowstyle="->", lw=0.7, color="#888888"))

# --- Panel B: subtree scan ---
# GAME4's three OG0000319 subtrees are paralog clades, not GAME4 copies: relabel them by
# clade so the figure cannot be misread (sub01 = chr6 paralog, sub02 = chr8 paralog,
# sub03 = the true chr10 GAME4). Other families keep their subNN labels.
_GAME4_CLADE = {"GAME4_sub01": "GAME4 chr6-paralog", "GAME4_sub02": "GAME4 chr8-paralog",
                "GAME4_sub03": "GAME4 (chr10)"}
_sub_label = lambda s: _GAME4_CLADE.get(s, s.replace("_sub", " sub"))
ysB = dot_panel(axB, subt, [_sub_label(r["subtree"]) for r in subt],
                lambda r: r["relax_p"], lambda r: r["busted_p"],
                "Ortholog subtree scan (RELAX + BUSTED + aBSREL)")
fig.text(0.05, 0.485, "b", **PANEL_KW)
# flag the one off-scale RELAX point: GAME6_sub01 k on the upper boundary, a
# long-macrocarpon-paralog-branch blow-up (uninterpretable, not a reliable hit).
_g6 = next((r for r in subt if r["subtree"] == "GAME6_sub01"), None)
if _g6 is not None and nlp(_g6["relax_p"]) > XMAX:
    yg6 = ysB[[r["subtree"] for r in subt].index("GAME6_sub01")]
    # Place the callout in the empty top-right band (above GAME11 sub01) so it
    # clears the GAME4 chr8-paralog / chr10 rows and their BUSTED points; the
    # arrow runs down to the clamped off-scale marker on the GAME6 sub01 row.
    axB.annotate(f"GAME6 sub01 RELAX p = {float(_g6['relax_p']):.1e}\n"
                 f"k at upper bound (k = {float(_g6['relax_k']):.3g}), off-scale",
                 xy=(XMAX, yg6 + OFF), xytext=(0.95, yg6 + 6.3),
                 fontsize=6.0, color="#333333", ha="left", va="center",
                 arrowprops=dict(arrowstyle="->", lw=0.7, color="#888888",
                                 connectionstyle="arc3,rad=-0.18"))

# --- Panel C: per-branch dN/dS on the torvum-MATCHED set (GAME1/11/2/6), MLE + 95% profile CI ---
# S. torvum (wild) and S. macrocarpon are estimated on the SAME four families that carry real S. torvum
# data, so the two branches are directly comparable (README 30). Node1 is omitted (per revision — only the
# two terminal comparable branches shown). The aethiopicum and anguivi terminal branches carry ~0
# substitutions, so omega is not estimable.
pc = [(r"$S.\ torvum$ (wild)",            pb_match["torvum"],      C_REF),
      (r"$S.\ macrocarpon$",             pb_match["macrocarpon"], C_TEST)]
for i, (lab, (mle, lb, ub), col) in enumerate(pc):
    axC.errorbar(i, mle, yerr=[[mle - lb], [ub - mle]], fmt="o", ms=6, color=col,
                 ecolor=col, elinewidth=1.4, capsize=3, zorder=3)
    axC.text(i + 0.14, mle, f"{mle:.2f}", ha="left", va="center",
             fontsize=6.6, fontweight="bold", color="#333333")
axC.axhline(1.0, color="#B22222", ls="--", lw=1.0)
axC.text(0.5, 1.0, "neutrality  $\\omega=1$", color="#B22222", fontsize=5.8,
         ha="center", va="top")
axC.text(0.5, 0.70, r"$S.\ aethiopicum$, $S.\ anguivi$:" + "\nnot estimable\n($\\approx$0 substitutions)",
         transform=axC.transAxes, ha="center", va="center", fontsize=5.4,
         color="#555555", style="italic")
axC.set_xticks(range(len(pc)))
axC.set_xticklabels([p[0] for p in pc], fontsize=5.8, rotation=30, ha="right",
                    rotation_mode="anchor")
axC.set_xlim(-0.6, len(pc) - 0.4)
axC.set_ylim(0, 1.12)
axC.set_ylabel(r"per-branch dN/dS ($\omega$), matched set (GAME1/11/2/6)", fontsize=6.6)
axC.tick_params(axis="y", labelsize=6.8)
for s in ("right", "top"):
    axC.spines[s].set_visible(False)
# No in-panel title (global rule): caption carries the title, panel letter labels it.
fig.text(0.75, 0.965, "c", **PANEL_KW)

# --- shared legend for the dot panels ---
handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=C_RELAX,
                  markersize=7, label="RELAX (relaxation/intensification)"),
           Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BUSTED,
                  markersize=7, label="BUSTED (episodic diversifying)")]
axA.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1.30),
           fontsize=6.5, frameon=False, ncol=1, handletextpad=0.2)

fig.savefig(FIG / "Fig10_game_selection_summary.pdf")
fig.savefig(FIG / "Fig10_game_selection_summary.png", dpi=300)
# TIFF: RGB (flattened on white), LZW-compressed, 300 dpi (journal spec)
_tif = FIG / "Fig10_game_selection_summary.tiff"
fig.savefig(_tif, dpi=300, pil_kwargs={"compression": "tiff_lzw"})
from PIL import Image as _PILImage
_im = _PILImage.open(_tif)
if _im.mode == "RGBA":
    _bg = _PILImage.new("RGB", _im.size, (255, 255, 255))
    _bg.paste(_im, mask=_im.split()[3]); _im = _bg
else:
    _im = _im.convert("RGB")
_im.save(_tif, compression="tiff_lzw", dpi=(300, 300))

print(f"dN/dS Test={dnds_test:.4f} Reference={dnds_ref:.4f}")
_domhits = sum(1 for r in subt if r.get("absrel_dom_hits") not in ("", "-", None))
print(f"aBSREL domesticated-tip (aeth/mac) hits across {len(subt)} subtrees: {_domhits}")
print("wrote Fig10_game_selection_summary.{pdf,png,tiff} + source_data/Fig10_selection_summary.csv")
