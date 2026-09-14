#!/usr/bin/env python
"""Figure 5: NLR immune-receptor repertoire across the four assembled genomes.
NB-ARC-bearing genes (Pfam PF00931, gathering threshold) are the NLR set;
sub-classed by accompanying domain into TNL (TIR), RNL (RPW8) and CNL/other.
Panel A = stacked counts per species; Panel B = fraction carrying an LRR.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
PULL = ROOT / "results" / "cluster_pull"
FIG = ROOT / "results" / "figures"
for d in (FIG,):
    d.mkdir(parents=True, exist_ok=True)

rows = {r["species"]: r for r in
        csv.DictReader(open(PULL / "nlr/out/nlr_counts.tsv"), delimiter="\t")}
SPECIES = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
SP_IT = ["S. aethiopicum", "S. anguivi", "S. macrocarpon", "S. torvum"]

CNL = [int(rows[s]["CNL_other"]) for s in SPECIES]
TNL = [int(rows[s]["TNL"]) for s in SPECIES]
RNL = [int(rows[s]["RNL"]) for s in SPECIES]
TOT = [int(rows[s]["NLR_total"]) for s in SPECIES]
LRR = [int(rows[s]["NBARC_plus_LRR"]) for s in SPECIES]

fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.6, 3.0),
                               gridspec_kw={"width_ratios": [1.6, 1]})
x = range(len(SPECIES))
C = {"CNL": "#0072B2", "TNL": "#E69F00", "RNL": "#009E73"}

b1 = axA.bar(x, CNL, color=C["CNL"], label="CNL / other", width=0.66)
b2 = axA.bar(x, TNL, bottom=CNL, color=C["TNL"], label="TNL (TIR)", width=0.66)
b3 = axA.bar(x, RNL, bottom=[c + t for c, t in zip(CNL, TNL)],
             color=C["RNL"], label="RNL (RPW8)", width=0.66)
for i, tot in enumerate(TOT):
    axA.text(i, tot + 6, str(tot), ha="center", va="bottom",
             fontsize=6.5, fontweight="bold")
axA.set_xticks(list(x))
axA.set_xticklabels(SP_IT, style="italic", rotation=25, ha="right", fontsize=6)
axA.set_ylabel("NLR genes (NB-ARC bearing)")
axA.set_ylim(0, max(TOT) * 1.30)
axA.legend(frameon=False, fontsize=5.8, loc="upper center", ncol=3,
           bbox_to_anchor=(0.5, 1.0), handletextpad=0.4, columnspacing=1.0)
axA.set_title("A  NLR repertoire by class", loc="left",
              fontweight="bold", fontsize=8)

frac = [100 * l / t for l, t in zip(LRR, TOT)]
axB.bar(x, frac, color="#7A5195", width=0.6)
for i, f in enumerate(frac):
    axB.text(i, f + 0.4, f"{f:.0f}%", ha="center", va="bottom", fontsize=6)
axB.set_xticks(list(x))
axB.set_xticklabels(SP_IT, style="italic", rotation=25, ha="right", fontsize=6)
axB.set_ylabel("% of NLRs with detected LRR")
axB.set_ylim(0, max(frac) * 1.25)
axB.set_title("B  NB-ARC + LRR architecture", loc="left",
              fontweight="bold", fontsize=8)

fig.tight_layout()
for ext in ("pdf", "png", "tiff"):
    fig.savefig(FIG / f"Fig5_nlr_repertoire.{ext}", dpi=600)
print("wrote Fig5 NLR repertoire. totals:", dict(zip(SPECIES, TOT)))
