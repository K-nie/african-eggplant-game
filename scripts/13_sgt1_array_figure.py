#!/usr/bin/env python
"""Figure 6: SGT1 (sterol 3-beta-glucosyltransferase) chr6 locus across the four
Solanum genomes. The headline Paper 1 result is a genuine tandem expansion: five
evenly spaced same-strand SGT1 copies in S. aethiopicum and S. anguivi versus a
single ancestral copy in S. macrocarpon and S. torvum. Each row is a local chr6
window centred on the locus; gene arrows point 5' (minus strand) at their real
coordinates.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
SRC = ROOT / "results" / "source_data"
FIG = ROOT / "results" / "figures"

OKABE = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
         "macrocarpon": "#E69F00", "torvum": "#CC79A7"}
SP_IT = {"aethiopicum": "S. aethiopicum", "anguivi": "S. anguivi",
         "macrocarpon": "S. macrocarpon", "torvum": "S. torvum"}
ORDER = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]

rows = list(csv.DictReader(open(SRC / "Fig6_SGT1_array.csv")))
by_sp = {sp: [r for r in rows if r["species"] == sp] for sp in ORDER}
for sp in ORDER:
    by_sp[sp].sort(key=lambda r: int(r["start"]))

# uniform window width so tandem spacing is comparable across rows
PAD = 40_000
spans = [int(r["end"]) - int(r["start"]) for r in rows]
win = max(int(g[-1]["end"]) - int(g[0]["start"]) for g in by_sp.values()) + 2 * PAD

fig, axes = plt.subplots(4, 1, figsize=(7.2, 4.6), sharex=False)
fig.subplots_adjust(left=0.16, right=0.97, top=0.90, bottom=0.12, hspace=0.55)

for ax, sp in zip(axes, ORDER):
    genes = by_sp[sp]
    lo = int(genes[0]["start"])
    hi = int(genes[-1]["end"])
    centre = (lo + hi) / 2
    x0, x1 = centre - win / 2, centre + win / 2
    ax.plot([x0 + PAD / 2, x1 - PAD / 2], [0, 0], color="#999999", lw=1.0, zorder=1)
    for r in genes:
        s, e = int(r["start"]), int(r["end"])
        body = e - s
        # minus strand -> arrow head at the start (left)
        ax.add_patch(FancyArrow(
            e, 0, -(body), 0, width=0.34, head_width=0.55,
            head_length=min(2500, body * 0.6), length_includes_head=True,
            color=OKABE[sp], zorder=3, linewidth=0))
    n = len(genes)
    tag = f"{n} tandem copies" if n > 1 else "single copy"
    ax.text(0.015, 0.5, SP_IT[sp], transform=ax.transAxes, style="italic",
            ha="left", va="center", fontsize=8, fontweight="bold")
    ax.text(0.985, 0.86, tag, transform=ax.transAxes, ha="right", va="top",
            fontsize=7, color=OKABE[sp])
    ax.set_xlim(x0, x1)
    ax.set_ylim(-1.1, 1.1)
    ax.set_yticks([])
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    # Mb ticks
    ax.set_xticks([lo, hi])
    ax.set_xticklabels([f"{lo/1e6:.2f}", f"{hi/1e6:.2f}"], fontsize=6)
    ax.tick_params(axis="x", length=2, pad=1)
    ax.set_xlabel("chr6 position (Mb)", fontsize=6, labelpad=1)

axes[0].set_title("SGT1 (Solyc06g007980, sterol 3-β-glucosyltransferase) locus on chr6",
                  fontsize=9, fontweight="bold")

for ext, kw in (("pdf", {}), ("png", {"dpi": 300}), ("tiff", {"dpi": 300})):
    fig.savefig(FIG / f"Fig6_SGT1_tandem_array.{ext}", **kw)
print("wrote Fig6_SGT1_tandem_array.{pdf,png,tiff}")
