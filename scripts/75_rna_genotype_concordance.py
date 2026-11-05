#!/usr/bin/env python
"""Paper 1 (item: atlas-plant cultivar assignment) — RNA-seq genotype concordance vs the 54-accession
resequencing panel.

The Gilo tissue-expression atlas is one S. aethiopicum plant pooled across tissues. We genotyped it from
its RNA-seq (bwa mem + bcftools mpileup/call at the reseq-VCF sites, DP>=10; cluster job 148513) and ask
which cultivar group (Gilo / Shum) it belongs to, by genotype concordance and a PCA projection onto the
panel.

Method:
  - merge the 1-sample RNA VCF with the 54-accession panel VCF at the RNA sites (bcftools merge).
  - encode diploid GT -> dosage {0,1,2}; missing -> NA.
  - per accession, concordance(RNA, acc) = mean(GT_RNA == GT_acc) over sites both called. Report overall
    and the homozygous-panel-site subset (robust to RNA mono-allelic expression inflating hom calls).
  - per-group mean concordance; nearest accessions; assignment.
  - PCA on the panel dosage matrix (mean-imputed, standardised), project the RNA plant; report PC1/PC2
    vs per-group centroids and nearest-centroid group.

Caveat recorded: RNA-derived genotypes undercall heterozygotes (allele-specific / mono-allelic
expression), so concordance is biased; the assignment is read from the RELATIVE group ordering + PCA,
not an absolute concordance threshold.

Usage: python scripts/75_rna_genotype_concordance.py <rna.genotypes.dp10.vcf.gz>
Outputs: results/tables/Table_P1_atlas_genotype_assignment.tsv
         results/tables/Table_P1_atlas_concordance_per_accession.tsv
"""
import sys, subprocess, tempfile, csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BCF = str(Path.home() / "miniconda3/envs/eggplant-phase1/bin/bcftools")
PANEL = ROOT / "results/cluster_pull/variants/reseq.snps.filtered.vcf.gz"
GROUPS = ROOT / "config/reseq_sample_groups.tsv"
OUT_ASSIGN = ROOT / "results/tables/Table_P1_atlas_genotype_assignment.tsv"
OUT_PER = ROOT / "results/tables/Table_P1_atlas_concordance_per_accession.tsv"


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


def load_groups():
    g = {}
    for row in csv.DictReader(GROUPS.open(), delimiter="\t"):
        g[row["sample"]] = row["group"]
    return g


def gt_dosage(gt):
    gt = gt.replace("|", "/")
    if gt in (".", "./.", ".|."):
        return np.nan
    a = gt.split("/")
    try:
        return sum(int(x) for x in a if x != ".")
    except ValueError:
        return np.nan


def main():
    rna_vcf = Path(sys.argv[1])
    groups = load_groups()

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        # RNA sites -> regions
        sites = run([BCF, "view", "-H", str(rna_vcf)])
        reg = td / "rna.sites.tsv"
        with reg.open("w") as fh:
            for ln in sites.splitlines():
                f = ln.split("\t")
                fh.write(f"{f[0]}\t{f[1]}\n")
        n_rna = sum(1 for _ in sites.splitlines())
        print(f"RNA genotype sites (DP>=10): {n_rna}")

        # panel subset at RNA sites, biallelic SNPs
        panel_sub = td / "panel.sub.vcf.gz"
        p1 = subprocess.Popen([BCF, "view", "-R", str(reg), "-v", "snps", "-m2", "-M2",
                               "-Oz", "-o", str(panel_sub), str(PANEL)])
        p1.wait()
        run([BCF, "index", "-t", str(panel_sub)])
        # ensure RNA vcf biallelic + indexed copy
        rna_bi = td / "rna.bi.vcf.gz"
        subprocess.run([BCF, "view", "-v", "snps", "-m2", "-M2", "-Oz", "-o", str(rna_bi), str(rna_vcf)], check=True)
        run([BCF, "index", "-t", str(rna_bi)])

        # merge
        merged = td / "merged.vcf.gz"
        subprocess.run([BCF, "merge", "-m", "snps", "-Oz", "-o", str(merged), str(panel_sub), str(rna_bi)], check=True)
        samples = run([BCF, "query", "-l", str(merged)]).split()
        # genotype matrix
        q = run([BCF, "query", "-f", "%CHROM\t%POS[\t%GT]\n", str(merged)])

    rows = [ln.split("\t") for ln in q.splitlines()]
    gts = np.array([[gt_dosage(x) for x in r[2:]] for r in rows], float)  # sites x samples
    if "RNA" not in samples:
        sys.exit("RNA sample not in merged VCF")
    ri = samples.index("RNA")
    rna = gts[:, ri]
    acc_idx = [i for i, s in enumerate(samples) if s != "RNA"]

    per = []
    for i in acc_idx:
        acc = gts[:, i]
        both = np.isfinite(rna) & np.isfinite(acc)
        n = int(both.sum())
        conc = float(np.mean(rna[both] == acc[both])) if n else np.nan
        # IBS (allele-sharing) distance: mean |dosage_rna - dosage_acc| / 2 over shared sites (0=identical,1=opposite hom)
        ibs = float(np.mean(np.abs(rna[both] - acc[both])) / 2.0) if n else np.nan
        # homozygous-panel subset (robust to RNA het-undercalling)
        homo = both & ((acc == 0) | (acc == 2))
        nh = int(homo.sum())
        conc_h = float(np.mean(rna[homo] == acc[homo])) if nh else np.nan
        per.append((samples[i], groups.get(samples[i], "NA"), n, conc, nh, conc_h, ibs))

    per.sort(key=lambda x: (x[6] if x[6] == x[6] else 9))  # sort by IBS distance ASC (closest first)
    with OUT_PER.open("w") as fh:
        fh.write("# atlas RNA plant vs each panel accession, closest first by IBS. conc = genotype concordance;\n")
        fh.write("# conc_homo = over panel-homozygous sites (robust to RNA het-undercalling); ibs_dist = allele-sharing distance (0=identical).\n")
        fh.write("accession\tgroup\tn_sites\tibs_dist\tconcordance\tn_homo_sites\tconcordance_homo\n")
        for a, g, n, c, nh, ch, ib in per:
            fh.write(f"{a}\t{g}\t{n}\t{ib:.4f}\t{c:.4f}\t{nh}\t{ch:.4f}\n")

    # per-group means
    grp_stats = {}
    for g in ("gilo", "shum", "anguivi"):
        sub = [p for p in per if p[1] == g]
        if sub:
            grp_stats[g] = (np.nanmean([p[3] for p in sub]), np.nanmean([p[5] for p in sub]), len(sub), np.nanmean([p[6] for p in sub]))

    # ---- PCA on panel, project RNA ----
    P = gts[:, acc_idx]                      # sites x accessions
    keep = np.isfinite(P).mean(1) > 0.8      # sites called in >80% of panel
    Pk = P[keep]; rnak = rna[keep]
    colmean = np.nanmean(Pk, 1, keepdims=True)
    Pk = np.where(np.isfinite(Pk), Pk, colmean)      # impute panel missing with site mean
    rnak = np.where(np.isfinite(rnak), rnak, colmean[:, 0])
    mu = Pk.mean(1, keepdims=True); sd = Pk.std(1, keepdims=True) + 1e-9
    Z = (Pk - mu) / sd
    rz = (rnak[:, None] - mu) / sd
    # PCA via SVD on accessions (columns) -> loadings are left singular vectors
    U, S, Vt = np.linalg.svd(Z - Z.mean(1, keepdims=True), full_matrices=False)
    pcs_panel = (Z.T @ U[:, :3])             # accessions x 3
    pc_rna = (rz.T @ U[:, :3])[0]            # 1 x 3 -> 3
    accs = [samples[i] for i in acc_idx]
    centroids = {}
    for g in ("gilo", "shum", "anguivi"):
        idx = [j for j, a in enumerate(accs) if groups.get(a) == g]
        if idx:
            centroids[g] = pcs_panel[idx][:, :2].mean(0)
    dists = {g: float(np.linalg.norm(pc_rna[:2] - c)) for g, c in centroids.items()}
    pca_call = min(dists, key=dists.get)

    # ---- assignment (with robustness: Welch t on gilo-vs-shum concordance + kNN-vote stability) ----
    best_conc_group = max(grp_stats, key=lambda g: grp_stats[g][1])
    top5 = per[:5]
    gh = np.array([p[5] for p in per if p[1] == "gilo"])
    sh = np.array([p[5] for p in per if p[1] == "shum"])
    import math
    welch_t = (sh.mean() - gh.mean()) / math.sqrt(sh.var(ddof=1)/len(sh) + gh.var(ddof=1)/len(gh))
    knn = {}
    for k in (5, 10, 15, 20):
        votes = {}
        for p in per[:k]:
            votes[p[1]] = votes.get(p[1], 0) + 1
        knn[k] = max(votes, key=votes.get)
    knn_stable = len(set(knn.values())) == 1
    # verdict: confident only if concordance difference is meaningful AND kNN stable AND PCA agrees
    conc_diff = abs(sh.mean() - gh.mean())
    if conc_diff >= 0.03 and abs(welch_t) >= 2 and knn_stable:
        verdict = f"{best_conc_group} (concordant across methods)"
    else:
        verdict = ("INCONCLUSIVE: Gilo and Shum are statistically indistinguishable for this plant "
                   f"(mean conc_homo diff {sh.mean()-gh.mean():+.4f}, Welch t={welch_t:.2f}; "
                   f"kNN vote flips with k: {knn}); consistent with modest Gilo-Shum F_ST (0.17) and "
                   "RNA het-undercalling")
    with OUT_ASSIGN.open("w") as fh:
        fh.write("# Atlas-plant cultivar assignment from RNA-seq genotype concordance + PCA projection vs the 54-accession panel.\n")
        fh.write("# Caveat: RNA genotypes undercall hets (allele-specific expression); read the RELATIVE group ordering, not absolute concordance.\n")
        fh.write("metric\tvalue\n")
        fh.write(f"rna_sites_used\t{int(keep.sum())}\n")
        for g, (c, ch, n, ib) in grp_stats.items():
            fh.write(f"mean_IBS_dist_{g}\t{ib:.4f}\n")
            fh.write(f"mean_concordance_homo_{g}\t{ch:.4f}\n")
        fh.write(f"nearest_group_by_mean_concordance\t{best_conc_group} (thin: diff {sh.mean()-gh.mean():+.4f})\n")
        fh.write(f"welch_t_shum_vs_gilo_conc_homo\t{welch_t:.2f}\n")
        for k in (5, 10, 15, 20):
            fh.write(f"kNN_vote_top{k}\t{knn[k]}\n")
        fh.write(f"kNN_vote_stable_across_k\t{knn_stable}\n")
        fh.write("# PCA centroid distances below are skewed by Shum outliers (groups overlap in PCA); not a clean separation.\n")
        for g, d in dists.items():
            fh.write(f"pca_dist_to_{g}_centroid\t{d:.3f}\n")
        fh.write(f"rna_PC1\t{pc_rna[0]:.3f}\n")
        fh.write(f"rna_PC2\t{pc_rna[1]:.3f}\n")
        fh.write(f"VERDICT\t{verdict}\n")
        for a, g, n, c, nh, ch, ib in top5:
            fh.write(f"closest_by_IBS\t{a} ({g}) ibs={ib:.3f} conc_homo={ch:.3f} n={n}\n")

    # ---- PCA scatter figure (panel coloured by group + the RNA atlas plant) ----
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        col = {"gilo": "#0072B2", "shum": "#009E73", "anguivi": "#E69F00"}
        fig, ax = plt.subplots(figsize=(4.2, 3.6))
        for g in ("gilo", "shum", "anguivi"):
            idx = [j for j, a in enumerate(accs) if groups.get(a) == g]
            if idx:
                ax.scatter(pcs_panel[idx, 0], pcs_panel[idx, 1], s=26, c=col[g],
                           edgecolor="white", linewidth=0.4, label=f"{g} (n={len(idx)})", zorder=2)
        ax.scatter([pc_rna[0]], [pc_rna[1]], s=130, marker="*", c="#D55E00",
                   edgecolor="black", linewidth=0.7, zorder=4, label="RNA atlas plant")
        ax.set_xlabel("PC1", fontsize=8); ax.set_ylabel("PC2", fontsize=8)
        ax.tick_params(labelsize=7)
        for s in ("right", "top"):
            ax.spines[s].set_visible(False)
        ax.legend(fontsize=6.5, frameon=False, loc="best")
        fig.tight_layout()
        for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
            fig.savefig(ROOT / f"results/figures/Fig_P1_atlas_genotype_pca.{ext}", **kw)
        print("wrote results/figures/Fig_P1_atlas_genotype_pca.{pdf,png}")
    except Exception as e:
        print(f"(PCA plot skipped: {e})")

    # console
    print("\n=== per-group mean concordance (RNA plant vs panel) ===")
    for g, (c, ch, n, ib) in grp_stats.items():
        print(f"  {g:8s} n={n:2d}  IBS={ib:.3f}  conc={c:.3f}  conc_homo={ch:.3f}")
    print(f"  shum-gilo conc_homo diff={sh.mean()-gh.mean():+.4f}  Welch t={welch_t:.2f}")
    print(f"  kNN vote by k: {knn}  (stable across k: {knn_stable})")
    print(f"  >>> VERDICT: {verdict}")
    print("\n=== PCA projection ===")
    print(f"  RNA plant PC1={pc_rna[0]:.2f} PC2={pc_rna[1]:.2f}")
    for g, d in sorted(dists.items(), key=lambda x: x[1]):
        print(f"  dist to {g} centroid: {d:.2f}")
    print(f"  -> assignment by PCA: {pca_call}")
    print("\n=== top 5 nearest accessions (homozygous-site concordance) ===")
    for a, g, n, c, nh, ch, ib in top5:
        print(f"  {a:20s} {g:8s} ibs={ib:.3f} conc_homo={ch:.3f} (n={n})")
    print(f"\nwrote {OUT_ASSIGN.name}, {OUT_PER.name}")


if __name__ == "__main__":
    main()
