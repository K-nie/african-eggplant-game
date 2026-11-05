#!/usr/bin/env python
"""Comparative genome + annotation summary: Table 1, Figure 1, source data.
Reproducible: reads results/source_data/seqkit_genome_stats.tsv and the four
Mikado GFF3s; writes TSV + XLSX + per-panel source CSV + PDF/TIFF figure.
"""
import os
import subprocess
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# panel-letter styling (global rule: lowercase bold, top-left, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="left")

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
TAB = ROOT / "results" / "tables"
FIG = ROOT / "results" / "figures"
SRC = ROOT / "results" / "source_data"
for d in (TAB, FIG, SRC):
    d.mkdir(parents=True, exist_ok=True)

# genome_key -> metadata; order = table row order
GENOMES = [
    ("aethiopicum_Y11", dict(species="Solanum aethiopicum", cultivar="cv Y11",
        role="Focal reference (coordinate anchor)", assembly="T2T", source="NCBI GCA_054833515.1",
        fasta_tag="GCA_054833515.1_ASM5483351v1_genomic.fna", annot=None)),
    ("aethiopicum", dict(species="Solanum aethiopicum", cultivar="pangenome",
        role="Annotation backbone", assembly="chromosome-scale", source="SolGenomics (Benoit et al. 2025)",
        fasta_tag="Saethiopicum.fasta", annot="Saethiopicum")),
    ("anguivi", dict(species="Solanum anguivi", cultivar="wild",
        role="Wild progenitor (polarization)", assembly="chromosome-scale", source="SolGenomics (Benoit et al. 2025)",
        fasta_tag="Sanguivi.fasta", annot="Sanguivi")),
    ("macrocarpon", dict(species="Solanum macrocarpon", cultivar="gboma",
        role="Independent-domestication comparator", assembly="chromosome-scale", source="SolGenomics (Benoit et al. 2025)",
        fasta_tag="Smacrocarpon.fasta", annot="Smacrocarpon")),
    ("torvum", dict(species="Solanum torvum", cultivar="wild",
        role="Outgroup (rooting)", assembly="chromosome-scale", source="SolGenomics (Benoit et al. 2025)",
        fasta_tag="Storvum.fasta", annot="Storvum")),
    ("melongena_Gui5", dict(species="Solanum melongena", cultivar="cv Gui5",
        role="Brinjal comparator (coordinate anchor; annotation pending)", assembly="T2T",
        source="NCBI GCA_054833465.1", fasta_tag="GCA_054833465.1_ASM5483346v1_genomic.fna", annot=None)),
]

# --- assembly stats from seqkit ---
stats = pd.read_csv(SRC / "seqkit_genome_stats.tsv", sep="\t")
stats["base"] = stats["file"].apply(lambda p: os.path.basename(p))
stat_by_tag = {r["base"]: r for _, r in stats.iterrows()}

def count_feature(gff, feat):
    n = 0
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) > 2 and f[2] == feat:
                n += 1
    return n

def count_str(path, s):
    n = 0
    with open(path) as fh:
        for line in fh:
            if s in line:
                n += 1
    return n

rows = []
for key, m in GENOMES:
    s = stat_by_tag[m["fasta_tag"]]
    row = dict(
        Genome=key,
        Species=m["species"],
        Cultivar=m["cultivar"],
        Role=m["role"],
        Assembly=m["assembly"],
        Source=m["source"],
        Assembly_size_Mb=round(s["sum_len"] / 1e6, 1),
        Scaffolds=int(s["num_seqs"]),
        Scaffold_N50_Mb=round(s["N50"] / 1e6, 1),
        GC_pct=round(float(s["GC(%)"]), 2),
    )
    if m["annot"]:
        gdir = ROOT / "data" / "genomes" / key
        gff = gdir / f"{m['annot']}_genes.gff3"
        row["Genes"] = count_feature(gff, "gene")
        row["mRNAs"] = count_feature(gff, "mRNA")
        row["Primary_transcripts"] = count_str(gff, "primary_isoform=True")
        row["Proteins_OrthoFinder"] = count_str(ROOT / "data" / "proteomes" / f"{key}.fa", ">")
    else:
        for c in ("Genes", "mRNAs", "Primary_transcripts", "Proteins_OrthoFinder"):
            row[c] = None
    rows.append(row)

df = pd.DataFrame(rows)

# --- write table (TSV + XLSX) ---
tsv = TAB / "Table1_genome_annotation_summary.tsv"
df.to_csv(tsv, sep="\t", index=False)
with pd.ExcelWriter(TAB / "Table1_genome_annotation_summary.xlsx", engine="openpyxl") as xl:
    df.to_excel(xl, index=False, sheet_name="genome_summary")
df.to_csv(SRC / "Table1_source.csv", index=False)
print(f"wrote {tsv}")

# --- Figure 1: assembly size (all) + gene count (annotated) ---
OKABE = {"Solanum aethiopicum": "#0072B2", "Solanum anguivi": "#009E73",
         "Solanum macrocarpon": "#E69F00", "Solanum torvum": "#CC79A7",
         "Solanum melongena": "#D55E00"}
short = {k: v["species"].replace("Solanum ", "S. ") + ("\n(T2T)" if v["assembly"] == "T2T" else "")
         for k, v in GENOMES}
labels = [short[k] for k, _ in GENOMES]
colors = [OKABE[v["species"]] for _, v in GENOMES]
hatch = ["//" if v["assembly"] == "T2T" else "" for _, v in GENOMES]

# BUSCO completeness lives in the supplementary parity table (keyed by the short
# genome name), so pull it here rather than re-running BUSCO just for panel d.
busco = pd.read_csv(ROOT / "results" / "supplementary" / "paper1" /
                    "SupplementaryData_P1S1_genome_parity_busco.tsv", sep="\t")
busco_by_key = dict(zip(busco["species"], busco["BUSCO_complete_pct"]))

# Four panels: a/c span all six genomes (assembly-level), b/d the four that
# carry the consistent Mikado annotation + BUSCO scoring (the two T2T assemblies
# are unannotated here). The caption describes each panel; no titles on the art.
fig, ((axA, axB), (axC, axD)) = plt.subplots(2, 2, figsize=(7.2, 6.2))

# Panel a: assembly size (all six)
xa = range(len(df))
bars = axA.bar(xa, df["Assembly_size_Mb"] / 1000, color=colors, edgecolor="black", linewidth=0.5)
for b, h in zip(bars, hatch):
    b.set_hatch(h)
axA.set_xticks(list(xa)); axA.set_xticklabels(labels, rotation=45, ha="right", style="italic")
axA.set_ylabel("Assembly size (Gb)")
axA.axhline(0, color="black", lw=0.6)
# headroom so the T2T/chromosome-scale key clears the tallest bars
axA.set_ylim(0, (df["Assembly_size_Mb"].max() / 1000) * 1.30)
axA.text(-0.10, 1.12, "a", transform=axA.transAxes, **PANEL_KW)
# hatch key: hatched bars are the two T2T assemblies
axA.legend(handles=[Patch(facecolor="white", edgecolor="black", hatch="//",
                          label="T2T assembly"),
                    Patch(facecolor="white", edgecolor="black",
                          label="chromosome-scale")],
           loc="upper right", frameon=False, fontsize=5.5, handlelength=1.4)

# Panel b: gene count (annotated only)
ann = df[df["Genes"].notna()].reset_index(drop=True)
blab = [short[k].split("\n")[0] for k in ann["Genome"]]
bcol = [OKABE[sp] for sp in ann["Species"]]
xb = range(len(ann))
axB.bar(xb, ann["Genes"], color=bcol, edgecolor="black", linewidth=0.5)
for i, v in enumerate(ann["Genes"]):
    axB.text(i, v + 300, f"{int(v):,}", ha="center", va="bottom", fontsize=5)
axB.set_xticks(list(xb)); axB.set_xticklabels(blab, rotation=45, ha="right", style="italic")
axB.set_ylabel("Annotated protein-coding genes")
axB.set_ylim(0, ann["Genes"].max() * 1.12)
axB.text(-0.10, 1.12, "b", transform=axB.transAxes, **PANEL_KW)
# 4 of the 6 genomes carry the consistent Mikado annotation; the two T2T
# assemblies (panel a) are unannotated here, so this panel shows 4 bars.
axB.text(0.98, 0.02, "annotated genomes only (4 of 6)", transform=axB.transAxes,
         ha="right", va="bottom", fontsize=5, style="italic", color="#555555")

# Panel c: scaffold N50 (all six) — the contiguity axis the caption promises
xc = range(len(df))
cbars = axC.bar(xc, df["Scaffold_N50_Mb"], color=colors, edgecolor="black", linewidth=0.5)
for b, h in zip(cbars, hatch):
    b.set_hatch(h)
for i, v in enumerate(df["Scaffold_N50_Mb"]):
    axC.text(i, v + 1.0, f"{v:.0f}", ha="center", va="bottom", fontsize=5)
axC.set_xticks(list(xc)); axC.set_xticklabels(labels, rotation=45, ha="right", style="italic")
axC.set_ylabel("Scaffold N50 (Mb)")
axC.set_ylim(0, df["Scaffold_N50_Mb"].max() * 1.18)
axC.text(-0.10, 1.12, "c", transform=axC.transAxes, **PANEL_KW)

# Panel d: BUSCO completeness (annotated four). Full 0–100 scale on purpose —
# a truncated axis would exaggerate the tiny spread between four ~97% genomes.
dkeys = list(ann["Genome"])
dvals = [busco_by_key[k] for k in dkeys]
dcol = [OKABE[sp] for sp in ann["Species"]]
xd = range(len(dkeys))
axD.bar(xd, dvals, color=dcol, edgecolor="black", linewidth=0.5)
for i, v in enumerate(dvals):
    axD.text(i, v + 1.0, f"{v:.1f}", ha="center", va="bottom", fontsize=5)
axD.set_xticks(list(xd))
axD.set_xticklabels([short[k].split("\n")[0] for k in dkeys],
                    rotation=45, ha="right", style="italic")
axD.set_ylabel("BUSCO complete (%)")
axD.set_ylim(0, 108)
axD.text(-0.10, 1.12, "d", transform=axD.transAxes, **PANEL_KW)
axD.text(0.98, 0.02, "annotated genomes only (4 of 6)", transform=axD.transAxes,
         ha="right", va="bottom", fontsize=5, style="italic", color="#555555")

fig.tight_layout()
for ext in ("pdf", "png", "tiff"):
    fig.savefig(FIG / f"Fig1_genome_annotation_summary.{ext}", dpi=600)
print("wrote Fig1 (pdf/png/tiff)")

# per-panel source data
df[["Genome", "Species", "Assembly", "Assembly_size_Mb"]].to_csv(SRC / "Fig1a_assembly_size.csv", index=False)
ann[["Genome", "Species", "Genes"]].to_csv(SRC / "Fig1b_gene_count.csv", index=False)
df[["Genome", "Species", "Assembly", "Scaffold_N50_Mb"]].to_csv(SRC / "Fig1c_scaffold_n50.csv", index=False)
pd.DataFrame({"Genome": dkeys, "BUSCO_complete_pct": dvals}).to_csv(SRC / "Fig1d_busco.csv", index=False)
print("wrote Fig1 source data")
