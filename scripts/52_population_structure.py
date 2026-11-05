#!/usr/bin/env python
"""Paper 1 — genome-wide population-structure / kinship control for the organ contrast.

The organ-frequency contrast (README 12) assigns the 54 resequenced accessions to
three predefined groups — Gilo (fruit, n=21), Shum (leaf, n=29), wild anguivi (n=4) —
and reads F_ST/PBS between them. A reviewer can ask whether that grouping is a genuine
genetic partition or a cryptic-structure artifact: do Gilo and Shum actually form
distinct genetic clusters, and is there hidden sub-structure *within* a group that
could manufacture between-group differentiation? This script answers that with an
LD-thinned genome-wide PCA and a VanRaden kinship matrix, plus the genome-wide
baseline pairwise F_ST that contextualises the candidate-locus values.

Input:
  results/cluster_pull/variants/reseq.thinned_maf05_10kb.vcf.gz
      MAF >= 0.05, F_MISSING <= 0.2, LD-thinned to 1 SNP / 10 kb via bcftools +prune
      (built from reseq.snps.filtered.vcf.gz). 102,959 SNPs, 54 samples.
  config/reseq_sample_groups.tsv    sample -> group

Outputs:
  results/tables/Table_P1_structure_pca.tsv       per-sample PC1..PC6 + group
  results/tables/Table_P1_structure_summary.tsv   variance explained, between-group
                                                  variance fraction, genome-wide F_ST
  results/figures/Fig_P1_structure.{pdf,png}      PCA + kinship heatmap
"""
from __future__ import annotations
import subprocess, csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BCFTOOLS = Path.home() / "miniconda3/envs/eggplant-phase1/bin/bcftools"
VCF = ROOT / "results/cluster_pull/variants/reseq.thinned_maf05_10kb.vcf.gz"
GROUPS = ROOT / "config/reseq_sample_groups.tsv"
TAB_PCA = ROOT / "results/tables/Table_P1_structure_pca.tsv"
TAB_SUM = ROOT / "results/tables/Table_P1_structure_summary.tsv"
FIG_OUT = ROOT / "results/figures/Fig_P1_structure"


def run(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def load_groups():
    m = {}
    with GROUPS.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            m[row["sample"]] = row["group"]
    return m


def vcf_samples():
    return run([str(BCFTOOLS), "query", "-l", str(VCF)]).split()


def dosage_matrix(samples):
    """samples x SNPs alt-dosage matrix (0/1/2, nan missing)."""
    out = run([str(BCFTOOLS), "query", "-f", "[%GT\t]\n", str(VCF)])
    rows = []
    for ln in out.splitlines():
        gts = ln.rstrip("\t").split("\t")
        r = np.empty(len(gts))
        for i, gt in enumerate(gts):
            a = gt.replace("|", "/").split("/")
            alt = tot = 0
            for x in a:
                if x in (".", ""):
                    continue
                tot += 1
                if x != "0":
                    alt += 1
            r[i] = (2.0 * alt / tot) if tot > 0 else np.nan
        rows.append(r)
    return np.array(rows).T   # samples x SNPs


def main():
    gmap = load_groups()
    samples = vcf_samples()
    groups = np.array([gmap.get(s, "NA") for s in samples])
    print("samples:", len(samples), "groups:",
          {g: int((groups == g).sum()) for g in ("gilo", "shum", "anguivi")})

    D = dosage_matrix(samples)          # n_samp x n_snp
    print("dosage matrix:", D.shape)

    # per-SNP allele freq p; drop SNPs with any missing beyond a small tolerance,
    # then mean-impute the rest and keep polymorphic sites
    p = np.nanmean(D, axis=0) / 2.0
    keep = np.isfinite(p) & (p > 0) & (p < 1)
    # mean-impute residual missing dosages
    Dk = D[:, keep].copy()
    col_mean = np.nanmean(Dk, axis=0)
    inds = np.where(np.isnan(Dk))
    Dk[inds] = np.take(col_mean, inds[1])
    pk = p[keep]
    n_snp = Dk.shape[1]
    print("SNPs used for PCA/GRM:", n_snp)

    # EIGENSTRAT-style normalisation: centre and scale by sqrt(p(1-p))
    M = Dk - 2 * pk
    scale = np.sqrt(2 * pk * (1 - pk))
    Z = M / scale
    # PCA via SVD on samples x snps
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    pcs = U * S                          # sample scores
    var_expl = (S ** 2) / np.sum(S ** 2)

    # VanRaden GRM
    G = (M @ M.T) / np.sum(2 * pk * (1 - pk))

    # between-group variance fraction on the top PCs (a compact "does grouping
    # explain the genetic structure" statistic): eta^2 of group on PC1..PC3
    def eta2(vec):
        grand = vec.mean()
        ss_tot = np.sum((vec - grand) ** 2)
        ss_between = 0.0
        for g in ("gilo", "shum", "anguivi"):
            m = groups == g
            if m.sum():
                ss_between += m.sum() * (vec[m].mean() - grand) ** 2
        return ss_between / ss_tot if ss_tot > 0 else np.nan
    eta_pc = [eta2(pcs[:, k]) for k in range(3)]

    # genome-wide baseline pairwise Hudson/Bhatia F_ST (ratio-of-sums) between groups
    def gw_fst(gA, gB):
        iA = np.where(groups == gA)[0]
        iB = np.where(groups == gB)[0]
        pA = np.nanmean(D[iA][:, keep], axis=0) / 2
        pB = np.nanmean(D[iB][:, keep], axis=0) / 2
        nA = 2 * np.sum(np.isfinite(D[iA][:, keep]), axis=0)
        nB = 2 * np.sum(np.isfinite(D[iB][:, keep]), axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            num = (pA - pB) ** 2 - pA * (1 - pA) / (nA - 1) - pB * (1 - pB) / (nB - 1)
            den = pA * (1 - pB) + pB * (1 - pA)
        d = np.nansum(den)
        return float(np.nansum(num) / d) if d > 0 else np.nan
    fst_gs = gw_fst("gilo", "shum")
    fst_ga = gw_fst("gilo", "anguivi")
    fst_sa = gw_fst("shum", "anguivi")

    # ---- write tables ----
    with TAB_PCA.open("w") as o:
        o.write("sample\tgroup\t" + "\t".join(f"PC{k+1}" for k in range(6)) + "\n")
        for i, s in enumerate(samples):
            o.write(f"{s}\t{groups[i]}\t" +
                    "\t".join(f"{pcs[i, k]:.4f}" for k in range(6)) + "\n")
    with TAB_SUM.open("w") as o:
        o.write("# Genome-wide population-structure / kinship control\n")
        o.write(f"# SNPs (MAF>=0.05, 10kb-thinned, polymorphic): {n_snp} | "
                f"samples: {len(samples)}\n")
        o.write("metric\tvalue\n")
        for k in range(6):
            o.write(f"PC{k+1}_var_explained\t{var_expl[k]:.4f}\n")
        for k in range(3):
            o.write(f"PC{k+1}_group_eta2\t{eta_pc[k]:.4f}\n")
        o.write(f"genomewide_Fst_gilo_shum\t{fst_gs:.4f}\n")
        o.write(f"genomewide_Fst_gilo_anguivi\t{fst_ga:.4f}\n")
        o.write(f"genomewide_Fst_shum_anguivi\t{fst_sa:.4f}\n")
    print(f"wrote {TAB_PCA} and {TAB_SUM}")
    print(f"var explained PC1-3: {var_expl[:3].round(3)}; group eta^2 PC1-3: "
          f"{np.round(eta_pc,3)}")
    print(f"genome-wide F_ST: Gilo-Shum={fst_gs:.4f} Gilo-anguivi={fst_ga:.4f} "
          f"Shum-anguivi={fst_sa:.4f}")

    make_figure(samples, groups, pcs, var_expl, G, fst_gs, fst_ga, fst_sa)


def make_figure(samples, groups, pcs, var_expl, G, fst_gs, fst_ga, fst_sa):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style = ROOT / "config/eggplant_pub.mplstyle"
    if style.exists():
        plt.style.use(str(style))
    plt.rcParams["font.family"] = "serif"  # Paper 1: Times New Roman (set by the shared mplstyle)

    colour = {"gilo": "#D55E00", "shum": "#0072B2", "anguivi": "#009E73"}
    label = {"gilo": "Gilo (fruit)", "shum": "Shum (leaf)", "anguivi": "anguivi (wild)"}

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.6, 3.9))

    for g in ("gilo", "shum", "anguivi"):
        m = groups == g
        axA.scatter(pcs[m, 0], pcs[m, 1], c=colour[g], s=28, label=label[g],
                    edgecolor="white", linewidth=0.3)
    axA.set_xlabel(f"PC1 ({100*var_expl[0]:.1f}%)")
    axA.set_ylabel(f"PC2 ({100*var_expl[1]:.1f}%)")
    axA.legend(fontsize=7, frameon=False, loc="best")
    axA.text(-0.02, 1.02, "a", transform=axA.transAxes,
             fontweight="bold", fontsize=11, va="bottom", ha="right")

    # kinship heatmap ordered gilo, shum, anguivi
    order = np.concatenate([np.where(groups == g)[0]
                            for g in ("gilo", "shum", "anguivi")])
    Gord = G[np.ix_(order, order)]
    im = axB.imshow(Gord, cmap="viridis", aspect="equal")
    # group boundaries
    b1 = int((groups == "gilo").sum())
    b2 = b1 + int((groups == "shum").sum())
    for b in (b1, b2):
        axB.axhline(b - 0.5, color="white", lw=0.8)
        axB.axvline(b - 0.5, color="white", lw=0.8)
    axB.set_xticks([b1 / 2, (b1 + b2) / 2, (b2 + len(order)) / 2])
    axB.set_xticklabels(["Gilo", "Shum", "wild"], fontsize=8)
    axB.set_yticks([b1 / 2, (b1 + b2) / 2, (b2 + len(order)) / 2])
    axB.set_yticklabels(["Gilo", "Shum", "wild"], fontsize=8)
    fig.colorbar(im, ax=axB, fraction=0.046, pad=0.04, label="VanRaden kinship")
    axB.text(-0.02, 1.02, "b", transform=axB.transAxes,
             fontweight="bold", fontsize=11, va="bottom", ha="right")

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG_OUT}.{ext}", dpi=300, bbox_inches="tight")
    print(f"wrote {FIG_OUT}.pdf / .png")


if __name__ == "__main__":
    main()
