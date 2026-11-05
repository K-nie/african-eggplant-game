#!/usr/bin/env python
"""Orthogroup partition summary from OrthoFinder: Table 2, Figure 2, source data.
Fig2_orthogroup_summary (the canonical supplementary panel): (a) orthogroup
partition core/shared/species-specific with the single-copy core highlighted,
(b) genes assigned vs unassigned per genome. A separate UpSet of shared
orthogroups is written as Fig2c_orthogroup_upset — it is not cited in the
manuscript, so it ships only as an optional standalone. Reproducible from the
Results_* directory.
"""
from pathlib import Path
import glob
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# panel-letter styling (global rule: bold, lowercase, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="right")

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
RES = Path(sorted(glob.glob(str(ROOT / "data/orthofinder_out/Results_*")))[-1])
TAB = ROOT / "results" / "tables"
FIG = ROOT / "results" / "figures"
SRC = ROOT / "results" / "source_data"
for d in (TAB, FIG, SRC):
    d.mkdir(parents=True, exist_ok=True)

SPECIES = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
ITAL = {"aethiopicum": "S. aethiopicum", "anguivi": "S. anguivi",
        "macrocarpon": "S. macrocarpon", "torvum": "S. torvum"}
OKABE = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
         "macrocarpon": "#E69F00", "torvum": "#CC79A7"}

gc = pd.read_csv(RES / "Orthogroups/Orthogroups.GeneCount.tsv", sep="\t")
present = (gc[SPECIES] > 0)
n_present = present.sum(axis=1)
single = (gc[SPECIES] == 1).sum(axis=1)

part = pd.Series({
    "Single-copy core (1:1:1:1)": int(((gc[SPECIES] == 1).all(axis=1)).sum()),
    "Multi-copy core (all 4)": int(((n_present == 4) & ~(gc[SPECIES] == 1).all(axis=1)).sum()),
    "Shared (2-3 genomes)": int(((n_present >= 2) & (n_present <= 3)).sum()),
    "Species-specific (1 genome)": int((n_present == 1).sum()),
})
part.to_csv(SRC / "Fig2a_orthogroup_partition.csv", header=["orthogroups"])

# --- Table 2: overall + per-species assignment ---
# Statistics_Overall.tsv is a 2-col key/value block, then a 5-col distribution
# block after a blank line; keep only the key/value block.
kv = []
with open(RES / "Comparative_Genomics_Statistics/Statistics_Overall.tsv") as fh:
    for line in fh:
        if line.strip() == "":
            break
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            kv.append((parts[0], parts[1]))
ov = pd.DataFrame(kv, columns=["Metric", "Value"])
ov.to_csv(TAB / "Table2_orthogroup_statistics.tsv", sep="\t", index=False)
persp = pd.read_csv(RES / "Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv",
                    sep="\t", index_col=0)
persp.to_csv(TAB / "Table2b_orthogroup_per_species.tsv", sep="\t")
with pd.ExcelWriter(TAB / "Table2_orthogroup_statistics.xlsx", engine="openpyxl") as xl:
    ov.to_excel(xl, index=False, sheet_name="overall")
    persp.to_excel(xl, sheet_name="per_species")
    part.to_frame("orthogroups").to_excel(xl, sheet_name="partition")

# ---------- Figure 2 ----------
fig = plt.figure(figsize=(7.2, 2.8))
gs = fig.add_gridspec(1, 2, wspace=0.5)

# (a) partition bar
axA = fig.add_subplot(gs[0, 0])
pcol = ["#004E7C", "#0072B2", "#56B4E9", "#999999"]
axA.barh(range(len(part))[::-1], part.values, color=pcol, edgecolor="black", linewidth=0.4)
axA.set_yticks(range(len(part))[::-1]); axA.set_yticklabels(part.index)
for i, v in zip(range(len(part))[::-1], part.values):
    axA.text(v + part.max() * 0.01, i, f"{v:,}", va="center", fontsize=5.5)
axA.set_xlabel("Orthogroups"); axA.set_xlim(0, part.max() * 1.18)
# Panel title ("Orthogroup partition") dropped -> caption; the y-tick category
# names already name every partition class.
axA.text(-0.05, 1.12, "a", transform=axA.transAxes, **PANEL_KW)

# (b) genes assigned vs unassigned per species
axB = fig.add_subplot(gs[0, 1])
assigned = persp.loc["Number of genes in orthogroups"].astype(int)
unassigned = persp.loc["Number of unassigned genes"].astype(int)
x = range(len(SPECIES))
axB.bar(x, [assigned[s] for s in SPECIES], color=[OKABE[s] for s in SPECIES],
        edgecolor="black", linewidth=0.4, label="in orthogroups")
axB.bar(x, [unassigned[s] for s in SPECIES], bottom=[assigned[s] for s in SPECIES],
        color="#DDDDDD", edgecolor="black", linewidth=0.4, label="unassigned")
axB.set_xticks(list(x)); axB.set_xticklabels([ITAL[s] for s in SPECIES],
        rotation=30, ha="right", style="italic")
# headroom above the tallest stack so the legend clears the bars
_tot = [int(assigned[s]) + int(unassigned[s]) for s in SPECIES]
axB.set_ylim(0, max(_tot) * 1.22)
axB.set_ylabel("Genes")
axB.legend(loc="upper right", fontsize=5, frameon=False)
# Panel title ("Gene assignment") dropped -> caption; the y-label + legend already
# say these are genes in vs out of orthogroups.
axB.text(-0.05, 1.12, "b", transform=axB.transAxes, **PANEL_KW)

for ext in ("pdf", "png", "tiff"):
    fig.savefig(FIG / f"Fig2_orthogroup_summary.{ext}", dpi=600)
print("wrote Fig2 (pdf/png/tiff)")

# UpSet as its own clean figure (more reliable than embedding)
try:
    from upsetplot import UpSet, from_indicators
    ind = present.copy(); ind.columns = [ITAL[s] for s in SPECIES]
    data = from_indicators(list(ind.columns), ind.astype(bool))
    fig2 = plt.figure(figsize=(5.5, 3.6))
    UpSet(data, subset_size="count", show_counts=True, sort_by="cardinality",
          facecolor="#0072B2").plot(fig=fig2)
    # Standalone orphan figure (not cited in the manuscript): no baked-in title and
    # no panel letter — it stands alone, so a lone "C" would be meaningless. The
    # UpSet matrix labels the genome sets itself; any heading lives in a caption.
    for ext in ("pdf", "png", "tiff"):
        fig2.savefig(FIG / f"Fig2c_orthogroup_upset.{ext}", dpi=600)
    print("wrote Fig2c UpSet (pdf/png/tiff)")
except Exception as e:
    print("UpSet standalone failed:", e)

print("\nPartition:")
print(part.to_string())
