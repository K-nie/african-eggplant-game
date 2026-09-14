#!/usr/bin/env python
"""Figure: is each genome's NLR arsenal more lineage-private than its genome as a whole?

Two confounds make a raw NLR "private fraction" uninterpretable on its own:
  1. genome-wide skew -- the most-diverged taxon (S. torvum) carries the largest
     private fraction across ALL gene families, not just NLRs, because more time
     for gain/loss plus sequence divergence pushes true orthologs below the
     OrthoFinder similarity threshold;
  2. annotation-source heterogeneity between the four assemblies.
Both inflate a raw NLR private% for torvum regardless of any real immune-receptor
turnover. The confound-robust read-out is therefore each species' NLR private
fraction *relative to its own genome-wide private baseline*:
  ratio = NLR_private% / genome_private%      (1.0 = NLRs no more private than
                                               the genome background)
and a within-species one-sided Fisher test of NLR-private enrichment above that
background. Both the descriptive partition (panel A) and the enrichment ratio
(panel B, which the figure leads on) are computed here from source; the raw
private% is retained in the table but no cross-species test is run on it.

Occupancy classes (same rule for NLR genes and the genome-wide census):
  core     present in all 4 species
  shared   present in 2-3 species (accessory)
  private  present in 1 species only -- species-specific OG or an unassigned
           singleton (Orthogroups_UnassignedGenes.tsv)
"""
from pathlib import Path
import csv, glob
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
OF = Path(sorted(glob.glob(str(ROOT / "data/orthofinder_out/Results_*")))[-1])
NLR = ROOT / "results/cluster_pull/nlr/out/nlr_genes.tsv"
FIG = ROOT / "results/figures"
SRC = ROOT / "results/source_data"
TAB = ROOT / "results/tables"

SPP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]


def og_class(span_n):
    if span_n == 4:
        return "core"
    if span_n == 1:
        return "private"
    return "shared"


# ---------- gene -> orthogroup occupancy class (for NLR genes) ----------
gene2cls = {}
with open(OF / "Orthogroups/Orthogroups.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        present = [sp for sp in SPP if (row[sp] or "").strip()]
        cls = og_class(len(present))
        for sp in SPP:
            for g in (row[sp] or "").split(","):
                g = g.strip()
                if g:
                    gene2cls[g] = cls

# ---------- NLR genes -> class ----------
nlr = list(csv.DictReader(open(NLR), delimiter="\t"))
part = {sp: {"core": 0, "shared": 0, "private": 0} for sp in SPP}
unassigned = {sp: 0 for sp in SPP}
for r in nlr:
    sp, g = r["species"], r["gene"]
    cls = gene2cls.get(g)                 # not placed -> singleton = private
    if cls is None:
        cls = "private"
        unassigned[sp] += 1
    part[sp][cls] += 1

# ---------- genome-wide private baseline (all genes) ----------
# gene *counts* per OG from GeneCount + unassigned singletons, so the baseline is
# computed on exactly the same occupancy rule as the NLR partition.
gpriv = {sp: 0 for sp in SPP}
gtot = {sp: 0 for sp in SPP}
with open(OF / "Orthogroups/Orthogroups.GeneCount.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        cnt = {sp: int(row[sp]) for sp in SPP}
        priv = sum(1 for sp in SPP if cnt[sp] > 0) == 1
        for sp in SPP:
            gtot[sp] += cnt[sp]
            if priv:
                gpriv[sp] += cnt[sp]
with open(OF / "Orthogroups/Orthogroups_UnassignedGenes.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        for sp in SPP:
            if (row[sp] or "").strip():
                gpriv[sp] += 1
                gtot[sp] += 1

# ---------- per-species ratio + within-species Fisher enrichment ----------
stat = {}
for sp in SPP:
    c, s, p = part[sp]["core"], part[sp]["shared"], part[sp]["private"]
    nlr_tot = c + s + p
    nlr_pct = 100 * p / nlr_tot
    base_pct = 100 * gpriv[sp] / gtot[sp]
    ratio = nlr_pct / base_pct
    # 2x2: NLR (private / non-private) vs genome background (private / non-private)
    _, fp = fisher_exact([[p, nlr_tot - p], [gpriv[sp], gtot[sp] - gpriv[sp]]],
                         alternative="greater")
    stat[sp] = dict(core=c, shared=s, private=p, total=nlr_tot, nlr_pct=nlr_pct,
                    base_pct=base_pct, ratio=ratio, fisher_p=fp,
                    unassigned=unassigned[sp])

# ---------- locus-level ratio after tandem-array collapse (from script 31) ----------
TAND = TAB / "Table11_NLR_tandem_collapse_rank8.tsv"
if not TAND.exists():
    raise SystemExit("run scripts/31_nlr_tandem_collapse.py first (Table11 missing)")
with open(TAND) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        stat[r["species"]]["n_loci"] = int(r["nlr_loci"])
        stat[r["species"]]["locus_pct"] = float(r["locus_priv_pct"])
        stat[r["species"]]["locus_ratio"] = float(r["locus_ratio_vs_genome"])
        stat[r["species"]]["locus_fisher"] = float(r["fisher_p_locus"])

# ---------- tables ----------
SRC.mkdir(exist_ok=True); TAB.mkdir(exist_ok=True)
hdr = ["species", "core", "shared", "private", "total", "nlr_private_pct",
       "genome_private_pct", "nlr_baseline_ratio", "fisher_p_enrich_1sided",
       "nlr_loci", "nlr_locus_private_pct", "nlr_locus_ratio",
       "fisher_p_locus_1sided", "unassigned_singletons"]
tbl_rows = []
for sp in SPP:
    d = stat[sp]
    tbl_rows.append([sp, d["core"], d["shared"], d["private"], d["total"],
                     f"{d['nlr_pct']:.2f}", f"{d['base_pct']:.2f}",
                     f"{d['ratio']:.2f}", f"{d['fisher_p']:.2e}",
                     d["n_loci"], f"{d['locus_pct']:.2f}", f"{d['locus_ratio']:.2f}",
                     f"{d['locus_fisher']:.2e}", d["unassigned"]])
for dest in (SRC / "Fig12_nlr_partition.csv", TAB / "Table8_NLR_partition.tsv"):
    delim = "," if dest.suffix == ".csv" else "\t"
    with open(dest, "w", newline="") as fh:
        w = csv.writer(fh, delimiter=delim)
        w.writerow(hdr); w.writerows(tbl_rows)

# ---------- figure ----------
COL = {"core": "#2C7FB8", "shared": "#7FCDBB", "private": "#D95F02"}
fig = plt.figure(figsize=(8.4, 4.2))
axA = fig.add_axes([0.075, 0.16, 0.40, 0.70])
axB = fig.add_axes([0.60, 0.16, 0.34, 0.70])
x = range(len(SPP))

# --- Panel A: descriptive partition (no cross-species test) ---
for i, sp in enumerate(SPP):
    bottom = 0
    for cls in ("core", "shared", "private"):
        v = part[sp][cls]
        axA.bar(i, v, bottom=bottom, width=0.66, color=COL[cls],
                edgecolor="white", lw=0.8, zorder=3)
        if v >= 12:
            axA.text(i, bottom + v / 2, str(v), ha="center", va="center",
                     fontsize=7.5, color="white", fontweight="bold")
        bottom += v
    axA.text(i, bottom + 4, f"{sum(part[sp].values())}", ha="center", va="bottom",
             fontsize=8, fontweight="bold", color="#333333")

axA.set_xticks(list(x))
axA.set_xticklabels([f"S. {sp}" for sp in SPP], style="italic", fontsize=7.5)
axA.plot([-0.33, 1.33], [-30, -30], color="#0072B2", lw=1.6, clip_on=False)
axA.text(0.5, -34, "domesticated", ha="center", va="top", fontsize=7,
         color="#0072B2", clip_on=False)
axA.plot([1.67, 3.33], [-30, -30], color="#E69F00", lw=1.6, clip_on=False)
axA.text(2.5, -34, "wild", ha="center", va="top", fontsize=7,
         color="#E69F00", clip_on=False)
axA.set_ylabel("NLR genes", fontsize=8)
axA.set_ylim(0, 430)
axA.tick_params(axis="y", labelsize=7)
for s in ("right", "top"):
    axA.spines[s].set_visible(False)
axA.set_title("A   NLR repertoire partition (descriptive census)", fontsize=9,
              fontweight="bold", loc="left")
from matplotlib.patches import Patch
handles = [Patch(facecolor=COL["core"], label="core (all 4 species)"),
           Patch(facecolor=COL["shared"], label="shared (2-3 species)"),
           Patch(facecolor=COL["private"], label="private (1 species)")]
axA.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.20),
           fontsize=6.5, frameon=False, handlelength=1.1, ncol=3,
           columnspacing=1.0, handletextpad=0.4)

# --- Panel B: enrichment ratio, per gene vs after tandem-array collapse ---
# The gene-level ratio flags torvum as enriched; collapsing tandem arrays to
# independent loci removes it -- the confound-robust read-out.
C_GENE = "#8C8C8C"     # per-gene (pseudoreplicated)
C_LOCUS = "#CC79A7"    # per independent locus
w = 0.36
for i, sp in enumerate(SPP):
    d = stat[sp]
    axB.bar(i - w/2, d["ratio"], width=w, color=C_GENE, edgecolor="white",
            lw=0.6, zorder=3)
    axB.bar(i + w/2, d["locus_ratio"], width=w, color=C_LOCUS, edgecolor="white",
            lw=0.6, zorder=3)
    axB.text(i - w/2, d["ratio"] + 0.03, f"{d['ratio']:.2f}", ha="center",
             va="bottom", fontsize=6.6, color="#555555")
    axB.text(i + w/2, d["locus_ratio"] + 0.03, f"{d['locus_ratio']:.2f}",
             ha="center", va="bottom", fontsize=6.6, fontweight="bold",
             color="#7A1F6E")
axB.axhline(1.0, color="#B22222", ls="--", lw=1.1, zorder=1)
axB.text(3.55, 1.0, "parity", color="#B22222", fontsize=6.2, va="center",
         ha="left", clip_on=False)
# call out torvum's collapse across the parity line
dt = stat["torvum"]
axB.annotate("tandem arrays\ncollapsed", xy=(3 + w/2, dt["locus_ratio"]),
             xytext=(3 - 0.15, 1.52), fontsize=6.2, color="#7A1F6E",
             ha="center", va="bottom",
             arrowprops=dict(arrowstyle="->", lw=0.7, color="#7A1F6E"))
axB.set_xticks(list(x))
axB.set_xticklabels([f"S. {sp}" for sp in SPP], style="italic", fontsize=7.5,
                    rotation=25, ha="right")
axB.set_ylabel("NLR private% / genome private%", fontsize=8)
axB.set_ylim(0, 1.75)
axB.tick_params(axis="y", labelsize=7)
for s in ("right", "top"):
    axB.spines[s].set_visible(False)
from matplotlib.patches import Patch as _Patch
axB.legend(handles=[_Patch(facecolor=C_GENE, label="per NLR gene"),
                    _Patch(facecolor=C_LOCUS, label="per locus (arrays collapsed)")],
           loc="upper left", bbox_to_anchor=(0.0, -0.20), fontsize=6.2,
           frameon=False, handlelength=1.1, ncol=1, handletextpad=0.4)
axB.set_title("B   Private-fraction enrichment vs genome baseline", fontsize=9,
              fontweight="bold", loc="left")

for ext, kw in (("pdf", {}), ("png", {"dpi": 300}), ("tiff", {"dpi": 300})):
    fig.savefig(FIG / f"Fig12_nlr_partition.{ext}", **kw)

print(f"{'species':12} {'priv':>4} {'tot':>4} {'gene%':>6} {'base%':>6} "
      f"{'gRatio':>6} {'loci':>4} {'loc%':>5} {'lRatio':>6} {'lFisher':>9}")
for row in tbl_rows:
    print(f"{row[0]:12} {row[3]:>4} {row[4]:>4} {row[5]:>5}% {row[6]:>5}% "
          f"{row[7]:>6} {row[9]:>4} {row[10]:>4}% {row[11]:>6} {row[12]:>9}")
print("wrote Fig12_nlr_partition.{pdf,png,tiff} + Table8_NLR_partition.tsv + source_data")
