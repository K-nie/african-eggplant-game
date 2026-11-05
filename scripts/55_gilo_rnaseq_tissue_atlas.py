#!/usr/bin/env python
"""GAME/SGT pathway expression across Gilo organs (PRJNA523664 tissue atlas).

Descriptive within-genotype tissue atlas: quantifies the ten GAME/SGT pathway
genes across the four sampled Gilo organs (leaf, fruit, flower, root). This is
NOT a Gilo-vs-Shum crop contrast -- no Shum transcriptome exists. It only shows
whether, and where, the pathway is transcribed in the fruit crop.

salmon quant is run upstream (see the shell block in the README / this script's
run_quant step). This script reads the per-sample quant.sf files, sums TPM to the
gene level for each pathway gene, averages replicates within a tissue, and writes
a table + a families x tissues heatmap.
"""
import os
import subprocess
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
READS = os.path.join(ROOT, "data/transcriptomes/gilo_rnaseq")
INDEX = os.path.join(ROOT, "results/rnaseq_gilo/salmon_index")
QUANTDIR = os.path.join(ROOT, "results/rnaseq_gilo/quant")
TABLE = os.path.join(ROOT, "results/tables/Table_P1_gilo_tissue_expression.tsv")
FIGBASE = os.path.join(ROOT, "results/figures/Fig_P1_gilo_tissue_expression")

# Primary aethiopicum ortholog per family (the single-copy ortholog carried through
# the phylogenetics/selection analyses). GAME4 CORRECTED 2026-11-02: the true CYP88B1
# ortholog is the chr10 copy Solaet3_10g021600 (syntenic to tomato chr12, fruit-
# expressed 105.7 TPM, intact ORF), NOT the previously-anchored chr8 copy
# Solaet3_08g005700 -- a transposed paralog that is silent in all tissues and carried
# a misleading single tomato best-hit tag. See docs/analyses/26_game4_identity.md.
# SGT1 = a copy of the chr6 tandem array. Family order = pathway order.
FAMILY_GENE = [
    ("GAME1", "Solaet3_07g025830"),
    ("GAME2", "Solaet3_07g025770"),
    ("GAME4", "Solaet3_10g021600"),   # CYP88B1 (chr10; tomato-chr12-syntenic GAME4 ortholog)
    ("GAME6", "Solaet3_07g025820"),
    ("GAME7", "Solaet3_07g036450"),
    ("GAME11", "Solaet3_07g025790"),
    ("GAME18", "Solaet3_12g007260"),
    ("SGT1", "Solaet3_06g003140"),
    ("SGT2", "Solaet3_09g014820"),
    ("SGT3", "Solaet3_11g011340"),
]
TISSUE_ORDER = ["leaf", "fruit", "flower", "root"]


def load_manifest():
    rows = []
    with open(os.path.join(READS, "manifest.tsv")) as fh:
        for line in fh:
            run, libname, _ = line.rstrip("\n").split("\t")
            # libname e.g. RNA_Gilo_leaf_5 -> tissue = leaf
            tissue = libname.split("_")[2]
            rows.append((run, tissue, libname))
    return rows


def run_quant(manifest, threads=4):
    os.makedirs(QUANTDIR, exist_ok=True)
    for run, tissue, libname in manifest:
        out = os.path.join(QUANTDIR, run)
        if os.path.exists(os.path.join(out, "quant.sf")):
            continue
        r1 = os.path.join(READS, f"{run}_1.fastq.gz")
        r2 = os.path.join(READS, f"{run}_2.fastq.gz")
        cmd = [
            "salmon", "quant", "-i", INDEX, "-l", "A",
            "-1", r1, "-2", r2, "-p", str(threads),
            "--validateMappings", "-o", out,
        ]
        print("quant:", run, tissue, flush=True)
        subprocess.run(cmd, check=True)


def gene_tpm_for_sample(run, gene_prefixes):
    """Sum TPM over all isoform transcripts of each gene in one sample."""
    sf = pd.read_csv(os.path.join(QUANTDIR, run, "quant.sf"), sep="\t")
    # Name column like 'mRNA:Solaet3_06g020090.1'
    out = {}
    for fam, gene in gene_prefixes:
        mask = sf["Name"].str.startswith(f"mRNA:{gene}.")
        out[fam] = float(sf.loc[mask, "TPM"].sum())
    return out


def main():
    manifest = load_manifest()
    run_quant(manifest)

    # Per-sample gene-level TPM.
    per_sample = {}
    for run, tissue, libname in manifest:
        per_sample[run] = gene_tpm_for_sample(run, FAMILY_GENE)

    fams = [f for f, _ in FAMILY_GENE]
    # Long table: family x sample TPM, with tissue label.
    recs = []
    for run, tissue, libname in manifest:
        for fam in fams:
            recs.append({"family": fam, "run": run, "tissue": tissue,
                         "replicate": libname, "TPM": per_sample[run][fam]})
    long = pd.DataFrame(recs)

    # Tissue means (family x tissue).
    mean_tab = (long.groupby(["family", "tissue"])["TPM"].mean()
                .unstack("tissue").reindex(fams)[TISSUE_ORDER])

    # Assemble the wide output table: per-sample TPM columns + per-tissue means.
    wide = long.pivot_table(index="family", columns="replicate", values="TPM").reindex(fams)
    for t in TISSUE_ORDER:
        n = sum(1 for _, tis, _ in manifest if tis == t)
        wide[f"mean_{t}_n{n}"] = mean_tab[t]
    wide.insert(0, "aeth_gene", [g for _, g in FAMILY_GENE])
    os.makedirs(os.path.dirname(TABLE), exist_ok=True)
    with open(TABLE, "w") as fh:
        fh.write("# GAME/SGT expression across Gilo organs (PRJNA523664 tissue atlas)\n")
        fh.write("# Within-genotype (Gilo/fruit-crop) atlas only; NOT a Gilo-vs-Shum crop contrast (no Shum RNA-seq exists).\n")
        fh.write("# salmon quant TPM, gene-level (isoforms summed), primary aethiopicum ortholog per family.\n")
        fh.write(f"# replicate n per tissue: leaf={sum(1 for _,t,_ in manifest if t=='leaf')}, "
                 f"fruit={sum(1 for _,t,_ in manifest if t=='fruit')}, "
                 f"flower={sum(1 for _,t,_ in manifest if t=='flower')}, "
                 f"root={sum(1 for _,t,_ in manifest if t=='root')}\n")
        wide.round(3).to_csv(fh, sep="\t")
    print("wrote", TABLE)

    # ---- Figure: families x tissues TPM heatmap (log colour) ----
    # Paper 1 font override (Benjamin, 2026-10-12): Times New Roman 10 pt, serif.
    plt.rcParams.update({"font.family": "serif",
                         "font.serif": ["Times New Roman", "DejaVu Serif"],
                         "mathtext.fontset": "stix",
                         "font.size": 10, "axes.labelsize": 10,
                         "xtick.labelsize": 10, "ytick.labelsize": 10,
                         "legend.fontsize": 10})
    M = mean_tab.values.astype(float)
    fig, ax = plt.subplots(figsize=(3.6, 4.6))
    vmin = max(0.1, np.nanmin(M[M > 0]) * 0.8) if np.any(M > 0) else 0.1
    vmax = max(1.0, np.nanmax(M))
    im = ax.imshow(np.clip(M, vmin, None), aspect="auto",
                   cmap="viridis", norm=LogNorm(vmin=vmin, vmax=vmax))
    ax.set_xticks(range(len(TISSUE_ORDER)))
    labels = []
    for t in TISSUE_ORDER:
        n = sum(1 for _, tis, _ in manifest if tis == t)
        labels.append(f"{t}\n(n={n})")
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_yticks(range(len(fams)))
    ax.set_yticklabels(fams, fontsize=8)
    # annotate each cell with the TPM value
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            txt = f"{v:.0f}" if v >= 10 else f"{v:.1f}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=6.5,
                    color="white" if v < vmax * 0.35 else "black")
    # highlight the two lead organ-contrast loci (GAME4, SGT2)
    for lead in ("GAME4", "SGT2"):
        yi = fams.index(lead)
        ax.get_yticklabels()[yi].set_fontweight("bold")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("mean TPM (log scale)", fontsize=7)
    cbar.ax.tick_params(labelsize=6)
    # No figure title (global rule: the descriptive title lives only in the caption).
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIGBASE}.{ext}", dpi=300, bbox_inches="tight")
    print("wrote", FIGBASE + ".{pdf,png}")

    # console summary
    print("\nMean TPM (family x tissue):")
    print(mean_tab.round(1).to_string())


if __name__ == "__main__":
    main()
