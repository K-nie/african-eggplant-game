#!/usr/bin/env python
"""Paper 1 — block-bootstrap CIs and PBS sign-stability for the organ contrast.

README 12 reports point estimates of gene F_ST(Gilo,Shum) and the two PBS branches
(PBS_Gilo, PBS_Shum) at the nine GAME/SGT loci, and states as a caveat that "PBS signs
are stable but magnitudes are approximate" because anguivi (n=4) makes the outgroup
branch noisy. This script quantifies that caveat: it block-bootstraps the SNPs within
each gene (SNP = resampling unit) to put 95% CIs on gene F_ST, PBS_Gilo, and PBS_Shum,
and to measure how often the organ-partition read (which organ's branch pulled away
from wild — sign of PBS_Gilo - PBS_Shum) survives resampling.

The estimator is identical to scripts/40_organ_frequency_contrast.py: Bhatia/Hudson
per-site F_ST numerator/denominator, gene-level ratio-of-sums, and PBS via
T = -ln(1-F_ST). The bootstrap resamples the SAME SNP index set across all three
population pairs so the block structure is preserved (a resampled SNP contributes to
every pair at once).

Inputs (unchanged from script 40):
  results/cluster_pull/variants/reseq.snps.filtered.vcf.gz   panel VCF (54 samples)
  config/reseq_sample_groups.tsv                             sample -> group
  results/source_data/GAME_candidate_loci.bed                GAME gene windows

Outputs:
  results/tables/Table_P1_organ_contrast_bootstrap.tsv   per-gene point + 95% CI +
                                                         sign-stability fractions
  results/figures/Fig_P1_organ_contrast_bootstrap.{pdf,png}   PBS forest plot
"""
from __future__ import annotations
import subprocess, csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BCFTOOLS = Path.home() / "miniconda3/envs/eggplant-phase1/bin/bcftools"
VCF = ROOT / "results/cluster_pull/variants/reseq.snps.filtered.vcf.gz"
GROUPS = ROOT / "config/reseq_sample_groups.tsv"
BED = ROOT / "results/source_data/GAME_candidate_loci.bed"
TAB_OUT = ROOT / "results/tables/Table_P1_organ_contrast_bootstrap.tsv"
FIG_OUT = ROOT / "results/figures/Fig_P1_organ_contrast_bootstrap"

MIN_CALLED = 0.5       # matches script 40 per-SNP call filter
N_BOOT = 10000
SEED = 20260921


def run(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def load_groups():
    g = {"gilo": [], "shum": [], "anguivi": []}
    with GROUPS.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            g.setdefault(row["group"], []).append(row["sample"])
    return g


def vcf_samples():
    return run([str(BCFTOOLS), "query", "-l", str(VCF)]).split()


def gt_to_altcount(gt):
    a = gt.replace("|", "/").split("/")
    alt = tot = 0
    for x in a:
        if x in (".", ""):
            continue
        tot += 1
        if x != "0":
            alt += 1
    return alt, tot


def extract(regions_file, sample_order):
    cmd = [str(BCFTOOLS), "query", "-R", str(regions_file),
           "-f", "%CHROM\t%POS[\t%GT]\n", str(VCF)]
    out = run(cmd)
    chroms, poss, rows = [], [], []
    for ln in out.splitlines():
        f = ln.split("\t")
        chroms.append(f[0]); poss.append(int(f[1])); rows.append(f[2:])
    return np.array(chroms), np.array(poss), rows


def pop_freqs(gt_rows, idx):
    p = np.full(len(gt_rows), np.nan)
    an = np.zeros(len(gt_rows))
    for i, row in enumerate(gt_rows):
        alt = tot = 0
        for j in idx:
            a, t = gt_to_altcount(row[j])
            alt += a; tot += t
        an[i] = tot
        if tot > 0:
            p[i] = alt / tot
    return p, an


def fst_persite(p1, n1, p2, n2):
    """Bhatia/Hudson per-site numerator/denominator (nan-safe division upstream)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
        den = p1 * (1 - p2) + p2 * (1 - p1)
    return num, den


def T(fst):
    """PBS branch length T = -ln(1-F_ST), clipped like script 40."""
    fst = np.clip(fst, 0.0, 0.999)
    return -np.log(1.0 - fst)


def main():
    groups = load_groups()
    samples = vcf_samples()
    pos_of = {s: i for i, s in enumerate(samples)}
    idx = {g: [pos_of[s] for s in groups[g] if s in pos_of]
           for g in ("gilo", "shum", "anguivi")}
    print("populations:", {g: len(v) for g, v in idx.items()})

    genes = []
    with BED.open() as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            c, s, e, name, gid, strand, glen = ln.rstrip("\n").split("\t")
            genes.append(dict(chrom=c, start=int(s), end=int(e), gene=name,
                              gene_id=gid))
    game_bed = ROOT / "results/source_data/_game_regions_boot.tmp.bed"
    game_bed.write_text("".join(f"{g['chrom']}\t{g['start']}\t{g['end']}\n"
                                for g in genes))
    chroms, poss, gts = extract(game_bed, samples)
    game_bed.unlink(missing_ok=True)
    print(f"GAME-region SNPs extracted: {len(poss)}")

    pg, ng = pop_freqs(gts, idx["gilo"])
    ps, ns = pop_freqs(gts, idx["shum"])
    pa, na = pop_freqs(gts, idx["anguivi"])

    # same per-SNP call filter as script 40 (2N called >= MIN_CALLED in both organs)
    ok = (ng >= 2 * len(idx["gilo"]) * MIN_CALLED) & \
         (ns >= 2 * len(idx["shum"]) * MIN_CALLED)
    # QC exclusion (reviewer pass, 2026-11-03): drop locus SNPs failing per-SNP QC
    # (scripts/60) so the bootstrap CIs match the QC'd point estimates (scripts 40/53/56).
    _qcf = ROOT / "results/source_data/organ_qc_fail_positions.tsv"
    if _qcf.exists():
        _fail = set()
        for _ln in _qcf.read_text().splitlines():
            if _ln.strip():
                _c, _p = _ln.split("\t"); _fail.add((_c, int(_p)))
        _qc_ok = np.array([(chroms[i], int(poss[i])) not in _fail
                           for i in range(len(poss))])
        print(f"QC: excluded {int((ok & ~_qc_ok).sum())} locus SNPs failing per-SNP QC")
        ok = ok & _qc_ok

    # per-site num/den for the three population pairs; anguivi pairs are nan where
    # anguivi frequency is missing so nansum drops them (matches script 40 gene_fst).
    num_gs, den_gs = fst_persite(pg, ng, ps, ns)
    num_ga, den_ga = fst_persite(pg, ng, pa, na)
    num_sa, den_sa = fst_persite(ps, ns, pa, na)
    afin = np.isfinite(pa)
    for arr in (num_ga, den_ga, num_sa, den_sa):
        arr[~afin] = np.nan

    def ros_matrix(num, den, sample_idx):
        """ratio-of-sums F_ST for each bootstrap replicate (rows of sample_idx)."""
        n = np.nansum(num[sample_idx], axis=1)
        d = np.nansum(den[sample_idx], axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(d > 0, n / d, np.nan)

    def ros_point(num, den, m):
        n = np.nansum(num[m]); d = np.nansum(den[m])
        return (n / d) if d > 0 else np.nan

    rng = np.random.default_rng(SEED)
    rows = []
    for g in genes:
        gm = (chroms == g["chrom"]) & (poss >= g["start"]) & (poss <= g["end"]) & ok
        gidx = np.where(gm)[0]
        k = gidx.size
        rec = {**g, "n_snp": k}
        if k == 0:
            rows.append(rec)
            continue

        # point estimates (ratio-of-sums over the gene's SNPs)
        fgs_p = np.clip(ros_point(num_gs, den_gs, gm), 0, None)
        fga_p = np.clip(ros_point(num_ga, den_ga, gm), 0, None)
        fsa_p = np.clip(ros_point(num_sa, den_sa, gm), 0, None)
        pbs_gilo_p = (T(fgs_p) + T(fga_p) - T(fsa_p)) / 2
        pbs_shum_p = (T(fgs_p) + T(fsa_p) - T(fga_p)) / 2

        # SNP bootstrap: resample individual SNP indices i.i.d. with replacement
        # (not a contiguous LD block; intervals are therefore not LD-corrected)
        samp = gidx[rng.integers(0, k, size=(N_BOOT, k))]
        fgs_b = np.clip(ros_matrix(num_gs, den_gs, samp), 0, None)
        fga_b = np.clip(ros_matrix(num_ga, den_ga, samp), 0, None)
        fsa_b = np.clip(ros_matrix(num_sa, den_sa, samp), 0, None)
        pbs_gilo_b = (T(fgs_b) + T(fga_b) - T(fsa_b)) / 2
        pbs_shum_b = (T(fgs_b) + T(fsa_b) - T(fga_b)) / 2
        partition_b = pbs_gilo_b - pbs_shum_b  # >0 => fruit branch pulled away more

        def ci(a):
            a = a[np.isfinite(a)]
            return (np.percentile(a, 2.5), np.percentile(a, 97.5))

        fgs_lo, fgs_hi = ci(fgs_b)
        pg_lo, pg_hi = ci(pbs_gilo_b)
        ps_lo, ps_hi = ci(pbs_shum_b)
        part_p = pbs_gilo_p - pbs_shum_p
        # fraction of reps whose organ-partition sign matches the point estimate
        if part_p != 0 and np.isfinite(part_p):
            sign_stab = float(np.mean(np.sign(partition_b) == np.sign(part_p)))
        else:
            sign_stab = np.nan
        # fraction of reps with each PBS branch strictly positive
        gilo_pos = float(np.mean(pbs_gilo_b > 0))
        shum_pos = float(np.mean(pbs_shum_b > 0))

        rec.update(dict(
            gene_fst_gs=fgs_p, gene_fst_gs_lo=fgs_lo, gene_fst_gs_hi=fgs_hi,
            pbs_gilo=pbs_gilo_p, pbs_gilo_lo=pg_lo, pbs_gilo_hi=pg_hi,
            pbs_shum=pbs_shum_p, pbs_shum_lo=ps_lo, pbs_shum_hi=ps_hi,
            partition=part_p, partition_sign_stability=sign_stab,
            pbs_gilo_pos_frac=gilo_pos, pbs_shum_pos_frac=shum_pos))
        rows.append(rec)
        print(f"{g['gene']:7s} nSNP={k:3d} Fst={fgs_p:.3f}[{fgs_lo:.3f},{fgs_hi:.3f}] "
              f"PBSg={pbs_gilo_p:+.3f}[{pg_lo:+.3f},{pg_hi:+.3f}] "
              f"PBSs={pbs_shum_p:+.3f}[{ps_lo:+.3f},{ps_hi:+.3f}] "
              f"signStab={sign_stab if sign_stab==sign_stab else float('nan'):.2f}")

    cols = ["gene", "gene_id", "chrom", "n_snp",
            "gene_fst_gs", "gene_fst_gs_lo", "gene_fst_gs_hi",
            "pbs_gilo", "pbs_gilo_lo", "pbs_gilo_hi",
            "pbs_shum", "pbs_shum_lo", "pbs_shum_hi",
            "partition", "partition_sign_stability",
            "pbs_gilo_pos_frac", "pbs_shum_pos_frac"]
    with TAB_OUT.open("w") as o:
        o.write("# Block-bootstrap 95% CIs + PBS sign-stability for the organ contrast\n")
        o.write(f"# pops: Gilo n={len(idx['gilo'])}, Shum n={len(idx['shum'])}, "
                f"anguivi n={len(idx['anguivi'])} | resampling unit: SNP within gene | "
                f"N_boot={N_BOOT} | seed={SEED} | 95% CI = 2.5/97.5 percentile\n")
        o.write("# partition = PBS_gilo - PBS_shum (>0 fruit branch, <0 leaf branch); "
                "partition_sign_stability = frac of reps matching point-estimate sign\n")
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(
                (f"{r[c]:.4f}" if isinstance(r.get(c), float) else str(r.get(c, "NA")))
                for c in cols) + "\n")
    print(f"\nwrote {TAB_OUT}")

    make_figure(rows)


def make_figure(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style = ROOT / "config/eggplant_pub.mplstyle"
    if style.exists():
        plt.style.use(str(style))
    plt.rcParams["font.family"] = "serif"  # Paper 1: Times New Roman (set by the shared mplstyle)

    tested = [r for r in rows if r.get("n_snp", 0) > 0]
    tested = sorted(tested, key=lambda r: r["partition"], reverse=True)
    labels = [r["gene"] for r in tested]
    y = np.arange(len(tested))[::-1]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, 4.2), sharey=True)

    # panel A: PBS_gilo and PBS_shum with 95% CI (fruit vs leaf branch)
    c_gilo, c_shum = "#D55E00", "#0072B2"  # Okabe-Ito orange / blue
    off = 0.16
    for r, yy in zip(tested, y):
        axA.plot([r["pbs_gilo_lo"], r["pbs_gilo_hi"]], [yy + off] * 2,
                 color=c_gilo, lw=1.3, zorder=2)
        axA.plot([r["pbs_shum_lo"], r["pbs_shum_hi"]], [yy - off] * 2,
                 color=c_shum, lw=1.3, zorder=2)
    axA.scatter([r["pbs_gilo"] for r in tested], y + off, s=22, color=c_gilo,
                zorder=3, label="PBS Gilo (fruit)")
    axA.scatter([r["pbs_shum"] for r in tested], y - off, s=22, color=c_shum,
                zorder=3, label="PBS Shum (leaf)")
    axA.axvline(0, color="0.6", lw=0.8, ls="--")
    axA.set_yticks(y); axA.set_yticklabels(labels)
    axA.set_xlabel("PBS branch length (95% CI)")
    axA.legend(fontsize=7, loc="lower right", frameon=False)
    axA.text(-0.02, 1.02, "a", transform=axA.transAxes,
             fontweight="bold", fontsize=11, va="bottom", ha="right")

    # panel b: organ-partition sign stability
    stab = [100 * r["partition_sign_stability"] if
            r["partition_sign_stability"] == r["partition_sign_stability"] else 0
            for r in tested]
    bar_c = [c_gilo if r["partition"] > 0 else c_shum for r in tested]
    axB.barh(y, stab, color=bar_c, height=0.6)
    axB.axvline(95, color="0.4", lw=0.8, ls=":")
    axB.set_xlim(0, 100)
    axB.set_xlabel("Organ-partition sign stability (% of 10,000 reps)")
    axB.text(-0.02, 1.02, "b", transform=axB.transAxes,
             fontweight="bold", fontsize=11, va="bottom", ha="right")

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG_OUT}.{ext}", dpi=300, bbox_inches="tight")
    print(f"wrote {FIG_OUT}.pdf / .png")


if __name__ == "__main__":
    main()
