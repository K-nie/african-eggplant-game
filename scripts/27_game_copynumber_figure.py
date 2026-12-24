#!/usr/bin/env python
"""Figure: GAME/SGT copy number and presence/absence across the four genomes.

The coding-sequence selection scan came back null, so the structural signal of
SGA domestication -- if there is one -- lives in gene dosage, not dN/dS. This
grid reads the curated per-family inventory (game_inventory.tsv) and shows copy
number per family per species, each species labelled by its role (aethiopicum
domesticated; anguivi its wild progenitor; macrocarpon an independent
domestication; torvum the wild outgroup). The tree is (((aeth,anguivi),mac),tor),
so aeth+anguivi form a clade but mac+torvum do not -- an earlier
"domesticated/wild" 2+2 split was both phylogenetically wrong (mac+torvum are not
a clade) and biologically backwards (anguivi is wild, macrocarpon is a
domesticate), so copy-number signal is read per species, not per imposed pair.
Nine genes (GAME17 and GAME18 removed 2026-12-23: no ortholog in any genome). The inventory is
results/tables/Table3_GAME_inventory.tsv (GAME2 and GAME6 at 1 in every genome after the ortholog
audit). SGT1 5:5:1:1 is the tandem expansion; GAME7 is absent from S. torvum.
GAME4's raw orthogroup count (5:4:5:1) is inflated by dispersed P450 paralogs; its
true ortholog is 1:1:1:0 (chr10; torvum absent), marked with * (explained in the legend).
No call-out text or leader lines in the figure (2026-12-23); the legend carries the reading.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
INV = ROOT / "results/tables/Table3_GAME_inventory.tsv"
REMOVED = {"GAME17", "GAME18"}   # no ortholog in any genome (results/game17_18_orthology)
FIG = ROOT / "results/figures"
SRC = ROOT / "results/source_data"

SPP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
# per-species role, consistent with Fig_P1_game_copynumber_phylo (S14) and the
# species tree (((aeth,anguivi),mac),tor); no false domesticated/wild 2+2 split
ROLE = {"aethiopicum": "domesticated", "anguivi": "wild\nprogenitor",
        "macrocarpon": "independent\ndomestication", "torvum": "wild\noutgroup"}
# families whose displayed OG count overstates the true ortholog dosage
CURATION_FLAG = {"GAME4"}

rows = [r for r in csv.DictReader((l for l in open(INV) if not l.startswith("#")), delimiter="\t")
        if r["gene"] not in REMOVED]

# ---------- source data ----------
SRC.mkdir(exist_ok=True)
with open(SRC / "Fig11_game_copynumber.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["gene", "class", "enzyme"] + SPP + ["interpretation", "og_count_flag"])
    for r in rows:
        w.writerow([r["gene"], r["class"], r["enzyme"]] + [r[s] for s in SPP]
                   + [r["interpretation"], "OG-inflated" if r["gene"] in CURATION_FLAG else ""])

# ---------- figure ----------
n = len(rows)
fig = plt.figure(figsize=(4.2, 4.6))
ax = fig.add_axes([0.16, 0.12, 0.80, 0.78])
cmap = plt.get_cmap("YlGnBu")
norm = Normalize(vmin=0, vmax=5)

for i, r in enumerate(rows):
    y = n - 1 - i
    for j, sp in enumerate(SPP):
        c = int(r[sp])
        if c == 0:                                   # presence/absence: absent
            ax.add_patch(Rectangle((j, y), 1, 1, facecolor="#F2F2F2",
                                   edgecolor="white", lw=1.5, hatch="////"))
            ax.text(j + 0.5, y + 0.5, "0", ha="center", va="center",
                    fontsize=8, color="#B22222", fontweight="bold")
        else:
            ax.add_patch(Rectangle((j, y), 1, 1, facecolor=cmap(norm(c)),
                                   edgecolor="white", lw=1.5))
            txt = f"{c}*" if r["gene"] in CURATION_FLAG else str(c)
            ax.text(j + 0.5, y + 0.5, txt, ha="center", va="center", fontsize=8,
                    color="white" if c >= 3 else "#222222", fontweight="bold")
    ax.text(-0.15, y + 0.5, r["gene"], ha="right", va="center", fontsize=8)

# per-species header: italic name + role (no false domesticated/wild grouping)
ROLE_COL = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
            "macrocarpon": "#E69F00", "torvum": "#555555"}
for j, sp in enumerate(SPP):
    ax.text(j + 0.5, n + 0.66, f"S. {sp}", ha="center", va="bottom", fontsize=6.8,
            style="italic", rotation=0)
    ax.text(j + 0.5, n + 0.06, ROLE[sp], ha="center", va="bottom", fontsize=5.6,
            color=ROLE_COL[sp], fontweight="bold", linespacing=0.95)

ax.set_xlim(-1.0, 4.05)
ax.set_ylim(-0.05, n + 1.15)
ax.axis("off")
# Baked-in title removed -> caption. The per-species name+role headers, gene-name
# row and the colourbar already carry every data identifier.

# colorbar
cax = fig.add_axes([0.30, 0.055, 0.58, 0.022])
sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
cb.set_label("copy number (0 = absent, hatched)", fontsize=6.8)
cb.ax.tick_params(labelsize=6)

for ext, kw in (("pdf", {}), ("png", {"dpi": 300}), ("tiff", {"dpi": 300})):
    fig.savefig(FIG / f"Fig11_game_copynumber.{ext}", **kw)

exp = [r["gene"] for r in rows if r["gene"] not in CURATION_FLAG
       and (int(r["aethiopicum"]) > 1 or int(r["anguivi"]) > 1)
       and int(r["aethiopicum"]) > int(r["macrocarpon"])]
pav = [r["gene"] for r in rows if 0 in (int(r["macrocarpon"]), int(r["torvum"]),
       int(r["aethiopicum"]), int(r["anguivi"]))]
print(f"aeth/anguivi-clade expansions (vs macrocarpon): {exp}")
print(f"presence/absence families: {pav}")
print("wrote Fig11_game_copynumber.{pdf,png,tiff} + source_data/Fig11_game_copynumber.csv")
