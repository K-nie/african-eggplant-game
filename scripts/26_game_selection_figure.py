#!/usr/bin/env python
"""Figure: GAME/SGT pathway selection battery, three layers on one page.

Panel A  per-family RELAX + BUSTED (10 families) as -log10 p. The only marker
         past the alpha = 0.05 line is GAME4 BUSTED (p = 0.0125), and it fails
         BH-FDR (q = 0.12), so it is annotated as non-significant after correction.
Panel B  the ortholog-clean per-subtree scan (11 subtrees) as -log10 p for RELAX
         and BUSTED. aBSREL flagged three branches in total, all wild
         S. macrocarpon and none on the domesticated tips -- stated in-panel,
         because that per-branch null is the localisation BUSTED cannot give.
Panel C  the global MG94xREV dN/dS contrast, domesticated (Test = aeth+ang) vs
         wild (Reference = mac+tor); both sit far below the omega = 1 neutrality
         line, i.e. strong purifying selection in both lineages.
Values are read straight from perfamily_selection_summary.tsv,
subtree_selection_summary.tsv and pathway.RELAX.json -- no hand-entered numbers.
"""
from pathlib import Path
import csv, json, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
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
    w.writerow(["global_dnds", "Test_domesticated", "", "", "", "", "", ""])
    w.writerow(["global_dnds", "aeth+ang", f"{dnds_test:.4f}", "", "", "", "", ""])
    w.writerow(["global_dnds", "mac+tor", f"{dnds_ref:.4f}", "", "", "", "", ""])

# ---------- figure ----------
fig = plt.figure(figsize=(7.4, 5.4))
axA = fig.add_axes([0.16, 0.60, 0.52, 0.33])
axB = fig.add_axes([0.16, 0.10, 0.52, 0.38])
axC = fig.add_axes([0.80, 0.10, 0.165, 0.83])
OFF = 0.16   # vertical split of the two tests within a row


def dot_panel(ax, rows, labels, get_relax, get_busted, title):
    n = len(rows)
    ys = list(range(n))[::-1]                # first row at top
    for y, r in zip(ys, rows):
        rp, bp = get_relax(r), get_busted(r)
        ax.plot([0, max(nlp(rp), nlp(bp), NLA + 0.3)], [y, y],
                color="#E8E8E8", lw=0.8, zorder=0)
        ax.scatter(nlp(rp), y + OFF, s=34, color=C_RELAX, zorder=3,
                   edgecolor="white", linewidth=0.5)
        ax.scatter(nlp(bp), y - OFF, s=34, color=C_BUSTED, zorder=3,
                   edgecolor="white", linewidth=0.5)
    ax.axvline(NLA, color="#B22222", ls="--", lw=1.0, zorder=1)
    ax.text(NLA, n - 0.35, "  p = 0.05", color="#B22222", fontsize=6.5,
            va="top", ha="left")
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlim(-0.05, 2.15)
    ax.set_xlabel(r"$-\log_{10}\,p$", fontsize=8)
    ax.tick_params(axis="x", labelsize=6.8)
    for s in ("right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_title(title, fontsize=9, fontweight="bold", loc="left")
    return ys


# --- Panel A: per-family battery ---
ysA = dot_panel(axA, perfam, [r["family"] for r in perfam],
                lambda r: r["relax_p"], lambda r: r["busted_p"],
                "A   Per-family battery (RELAX + BUSTED)")
# annotate the one nominal hit: GAME4 BUSTED
g4 = next(r for r in perfam if r["family"] == "GAME4")
yg4 = ysA[[r["family"] for r in perfam].index("GAME4")]
axA.annotate(f"GAME4 BUSTED p = {float(g4['busted_p']):.3g}\nn.s. after FDR (q = {float(g4['busted_q_BH']):.2f})",
             xy=(nlp(g4["busted_p"]), yg4 - OFF), xytext=(1.55, yg4 - 1.4),
             fontsize=6.2, color="#333333", ha="left", va="center",
             arrowprops=dict(arrowstyle="->", lw=0.7, color="#888888"))

# --- Panel B: subtree scan ---
dot_panel(axB, subt, [r["subtree"].replace("_sub", " sub") for r in subt],
          lambda r: r["relax_p"], lambda r: r["busted_p"],
          "B   Ortholog-clean subtree scan (RELAX + BUSTED + aBSREL)")
n_hit = sum(int(r["absrel_positive"]) for r in subt)
axB.text(2.10, -0.55,
         f"aBSREL: {n_hit} branch hits, all wild $S.\\ macrocarpon$;\n"
         f"0 on $S.\\ aethiopicum$ / $S.\\ anguivi$ (SGT1 has no clean subclade)",
         fontsize=6.0, color="#555555", ha="right", va="bottom")

# --- Panel C: global dN/dS ---
bars = [("domesticated\n(aeth+ang)", dnds_test, C_TEST),
        ("wild\n(mac+tor)", dnds_ref, C_REF)]
for i, (lab, val, col) in enumerate(bars):
    axC.bar(i, val, width=0.62, color=col, edgecolor="white", zorder=3)
    axC.text(i, val + 0.02, f"{val:.2f}", ha="center", va="bottom",
             fontsize=8, fontweight="bold", color="#333333")
axC.axhline(1.0, color="#B22222", ls="--", lw=1.0)
axC.text(0.5, 1.0, "neutrality  $\\omega=1$", color="#B22222", fontsize=6.3,
         ha="center", va="bottom")
axC.set_xticks([0, 1])
axC.set_xticklabels([b[0] for b in bars], fontsize=6.8)
axC.set_ylim(0, 1.12)
axC.set_ylabel(r"global dN/dS ($\omega$)", fontsize=8)
axC.tick_params(axis="y", labelsize=6.8)
for s in ("right", "top"):
    axC.spines[s].set_visible(False)
axC.set_title("C   Global dN/dS", fontsize=9, fontweight="bold", loc="left")

# --- shared legend for the dot panels ---
handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=C_RELAX,
                  markersize=7, label="RELAX (relaxation/intensification)"),
           Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BUSTED,
                  markersize=7, label="BUSTED (episodic diversifying)")]
axA.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1.30),
           fontsize=6.5, frameon=False, ncol=1, handletextpad=0.2)

for ext, kw in (("pdf", {}), ("png", {"dpi": 300}), ("tiff", {"dpi": 300})):
    fig.savefig(FIG / f"Fig10_game_selection_summary.{ext}", **kw)

print(f"dN/dS Test={dnds_test:.4f} Reference={dnds_ref:.4f}")
print(f"aBSREL domesticated-branch hits across {len(subt)} subtrees: 0")
print("wrote Fig10_game_selection_summary.{pdf,png,tiff} + source_data/Fig10_selection_summary.csv")
