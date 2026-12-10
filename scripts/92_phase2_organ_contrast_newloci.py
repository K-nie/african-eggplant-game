#!/usr/bin/env python
"""Paper 1 — Gilo-vs-Shum organ-partitioned allele-frequency contrast at GAME loci.

African eggplant was domesticated organ by organ: Gilo for fruit, Shum for leaves,
both from wild S. anguivi. If the steroidal-glycoalkaloid (GAME) pathway was retuned
organ-specifically, GAME loci should carry allele-frequency divergence between the
Gilo and Shum panels above what the genome shows on average.

Design (candidate-locus, not genome-wide — per the pre-registered plan):
  populations   Gilo (fruit, n=21), Shum (leaf, n=29), anguivi (wild, n=4) from the
                Song 2019 resequencing panel mapped to Solaet3 v1.5 (chr1..12).
  per SNP       Hudson F_ST(Gilo,Shum); delta = |p_Gilo - p_Shum|;
                PBS(Gilo; Shum, anguivi) and PBS(Shum; Gilo, anguivi) with anguivi
                as the wild outgroup (which organ pulled away from wild, and where).
  per gene      ratio-of-sums gene-level F_ST and pairwise F_ST -> PBS; SNP counts
                above the pre-registered detection floor (delta >= 0.35, F_ST >= 0.15).
  inference     each gene's mean per-SNP F_ST compared to an evenly-spaced,
                genome-wide background of same-width windows (empirical p); Holm
                (confirmatory) and BH (parallel) across the candidate loci.

XP-CLR is in the plan but needs a genetic map; none exists for this assembly, so it
is deferred (documented as a limitation) rather than run on a bogus uniform map.

Inputs:
  results/cluster_pull/variants/reseq.snps.filtered.vcf.gz   panel VCF (54 samples)
  config/reseq_sample_groups.tsv                             sample -> group
  results/source_data/GAME_newloci_P2.bed                GAME gene windows

Outputs:
  results/tables/Table_P2_organ_contrast_newloci.tsv       per-gene contrast + stats
  results/source_data/organ_contrast_newloci_per_snp.tsv   per-SNP values at GAME loci
  results/figures/Fig_P1_organ_contrast_*.{pdf,png}   figure set
"""
from __future__ import annotations
import subprocess, sys, csv, io
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BCFTOOLS = Path.home() / "miniconda3/envs/eggplant-phase1/bin/bcftools"
VCF = ROOT / "results/cluster_pull/variants/reseq.snps.filtered.vcf.gz"
GROUPS = ROOT / "config/reseq_sample_groups.tsv"
BED = ROOT / "results/source_data/GAME_newloci_P2.bed"
TAB_OUT = ROOT / "results/tables/Table_P2_organ_contrast_newloci.tsv"
SNP_OUT = ROOT / "results/source_data/organ_contrast_newloci_per_snp.tsv"

DELTA_FLOOR = 0.35
FST_FLOOR = 0.15
BG_WIN = 5000            # background window width (bp)
BG_SPACING = 1_000_000  # one background window every 1 Mb
BG_MIN_SNPS = 10        # minimum SNPs for a background window to count
MIN_CALLED = 0.5        # min fraction of called alleles per pop per SNP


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


def chrom_lengths():
    out = run([str(BCFTOOLS), "view", "-h", str(VCF)])
    L = {}
    for ln in out.splitlines():
        if ln.startswith("##contig="):
            body = ln[ln.index("<") + 1:ln.rindex(">")]
            d = dict(kv.split("=") for kv in body.split(","))
            L[d["ID"]] = int(d["length"])
    return L


def gt_to_altcount(gt):
    """'0/1' -> (alt_alleles, called_alleles); handles phased and missing."""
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
    """bcftools query GT over a regions BED -> (chrom, pos, GT matrix[str])."""
    cmd = [str(BCFTOOLS), "query", "-R", str(regions_file),
           "-f", "%CHROM\t%POS[\t%GT]\n", str(VCF)]
    out = run(cmd)
    chroms, poss, rows = [], [], []
    for ln in out.splitlines():
        f = ln.split("\t")
        chroms.append(f[0]); poss.append(int(f[1])); rows.append(f[2:])
    return chroms, np.array(poss), rows


def pop_freqs(gt_rows, idx):
    """Per-SNP alt allele freq p and called-allele count 2N for a population."""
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


def hudson_fst_persite(p1, n1, p2, n2):
    """Bhatia/Hudson per-site F_ST numerator and denominator (allele-based)."""
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    return num, den


def gene_fst(p1, n1, p2, n2, mask):
    num, den = hudson_fst_persite(p1[mask], n1[mask], p2[mask], n2[mask])
    d = np.nansum(den)
    return (np.nansum(num) / d) if d > 0 else np.nan


def main():
    groups = load_groups()
    samples = vcf_samples()
    pos_of = {s: i for i, s in enumerate(samples)}
    idx = {g: [pos_of[s] for s in groups[g] if s in pos_of] for g in
           ("gilo", "shum", "anguivi")}
    print("populations:", {g: len(v) for g, v in idx.items()})

    # ---- GAME candidate loci ----
    genes = []
    with BED.open() as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            c, s, e, name, gid, strand, glen = ln.rstrip("\n").split("\t")
            genes.append(dict(chrom=c, start=int(s), end=int(e), gene=name,
                              gene_id=gid))
    game_bed = ROOT / "results/source_data/_game_regions.tmp.bed"
    game_bed.write_text("".join(f"{g['chrom']}\t{g['start']}\t{g['end']}\n"
                                for g in genes))
    chroms, poss, gts = extract(game_bed, samples)
    print(f"GAME-region SNPs extracted: {len(poss)}")

    pg, ng = pop_freqs(gts, idx["gilo"])
    ps, ns = pop_freqs(gts, idx["shum"])
    pa, na = pop_freqs(gts, idx["anguivi"])
    chroms = np.array(chroms)

    # per-SNP quantities (guard tiny pop sizes; anguivi n=4 -> 2N up to 8)
    ok = (ng >= 2 * len(idx["gilo"]) * MIN_CALLED) & \
         (ns >= 2 * len(idx["shum"]) * MIN_CALLED)
    # QC exclusion (reviewer pass, 2026-11-03): drop locus SNPs that failed per-SNP QC
    # (ExcHet/DP/MQ/MQ0F; scripts/60). Fail positions lie only within the 11 loci, so
    # the genome-wide background windows below are unaffected. If the fail list is
    # absent the analysis runs unfiltered (pre-QC behaviour).
    qc_fail = set()
    qcf = ROOT / "results/source_data/organ_qc_fail_newloci.tsv"
    if qcf.exists():
        for ln in qcf.read_text().splitlines():
            if not ln.strip():
                continue
            cc, pp = ln.split("\t")
            qc_fail.add((cc, int(pp)))
        qc_ok = np.array([(chroms[i], int(poss[i])) not in qc_fail
                          for i in range(len(poss))])
        n_qc_drop = int((ok & ~qc_ok).sum())
        ok = ok & qc_ok
        print(f"QC: excluded {n_qc_drop} locus SNPs failing per-SNP QC "
              f"({len(qc_fail)} fail positions loaded)")
    else:
        print("QC: no fail-position list found — running UNFILTERED")
    delta = np.abs(pg - ps)
    num_gs, den_gs = hudson_fst_persite(pg, ng, ps, ns)
    fst_gs = np.where(den_gs > 0, num_gs / den_gs, np.nan)
    fst_gs = np.clip(fst_gs, 0, None)

    # write per-SNP table (GAME loci only), tagged by gene
    def which_gene(c, p):
        for g in genes:
            if g["chrom"] == c and g["start"] <= p <= g["end"]:
                return g["gene"]
        return "NA"
    with SNP_OUT.open("w") as o:
        o.write("chrom\tpos\tgene\tp_gilo\tp_shum\tp_anguivi\tdelta\tfst_gilo_shum\n")
        for i in range(len(poss)):
            if not ok[i]:
                continue
            o.write(f"{chroms[i]}\t{poss[i]}\t{which_gene(chroms[i], poss[i])}\t"
                    f"{pg[i]:.4f}\t{ps[i]:.4f}\t{pa[i]:.4f}\t{delta[i]:.4f}\t"
                    f"{fst_gs[i]:.4f}\n")

    # ---- genome-wide background: evenly-spaced windows ----
    L = chrom_lengths()
    bg_regions = ROOT / "results/source_data/_bg_regions.tmp.bed"
    with bg_regions.open("w") as o:
        for c in [f"chr{i}" for i in range(1, 13)]:
            if c not in L:
                continue
            start = BG_SPACING
            while start + BG_WIN < L[c]:
                o.write(f"{c}\t{start}\t{start + BG_WIN}\n")
                start += BG_SPACING
    bc, bp, bgts = extract(bg_regions, samples)
    bc = np.array(bc); bp = np.array(bp)
    print(f"background SNPs extracted: {len(bp)}")
    bpg, bng = pop_freqs(bgts, idx["gilo"])
    bps, bns = pop_freqs(bgts, idx["shum"])
    bok = (bng >= 2 * len(idx["gilo"]) * MIN_CALLED) & \
          (bns >= 2 * len(idx["shum"]) * MIN_CALLED)
    bnum, bden = hudson_fst_persite(bpg, bng, bps, bns)
    bfst = np.where(bden > 0, np.clip(bnum / bden, 0, None), np.nan)

    # background null distribution of window RATIO-OF-SUMS F_ST (reviewer pass,
    # 2026-11-03): the per-gene statistic the figure reports and the empirical p is
    # taken on is the Bhatia/Hudson ratio-of-sums gene_fst_gs = sum(num)/sum(den), so
    # the background windows must use the SAME estimator (not a window MEAN of per-SNP
    # F_ST). Window membership is IDENTICAL to the earlier scheme (>=10 Gilo+Shum-called,
    # finite-F_ST SNPs per 5 kb window, one window per 1 Mb) so the 1,002-window set and
    # script 56's validation gate are preserved; only the per-window aggregation changes
    # from a mean of per-SNP F_ST to the ratio-of-sums over the window's called SNPs.
    bg_win_fst = []
    wids_all = bp // BG_SPACING
    for c in [f"chr{i}" for i in range(1, 13)]:
        cm = (bc == c) & bok & np.isfinite(bfst)
        if cm.sum() == 0:
            continue
        for w in np.unique(wids_all[cm]):
            in_win = (bc == c) & (wids_all == w)
            member = in_win & bok & np.isfinite(bfst)
            if member.sum() < BG_MIN_SNPS:
                continue
            gs_mask = in_win & bok
            dsum = np.nansum(bden[gs_mask])
            if dsum > 0:
                # raw (unclipped) ratio-of-sums, matching gene_fst() and script 56's
                # per-window ros so the emp_p compares like with like; negative values
                # are normal Hudson/Bhatia noise around 0 and are kept.
                bg_win_fst.append(np.nansum(bnum[gs_mask]) / dsum)
    bg_win_fst = np.array(bg_win_fst)
    print(f"background windows (>= {BG_MIN_SNPS} SNPs): {len(bg_win_fst)}  "
          f"median F_ST={np.median(bg_win_fst):.4f}")

    # ---- per-gene summary + empirical p ----
    # Arrays are treated as ONE unit: BED windows sharing a gene
    # name (e.g. GAME31's two aeth copies) are POOLED — their SNP masks are unioned into a
    # single gene-level statistic, and the gene counts once toward Holm/BH. gene_id and
    # region columns are the union across the pooled windows.
    from scipy.stats import false_discovery_control
    from collections import OrderedDict
    grouped = OrderedDict()
    for g in genes:
        grouped.setdefault(g["gene"], []).append(g)
    results = []
    for name, feats in grouped.items():
        chrom = feats[0]["chrom"]
        start = min(f["start"] for f in feats); end = max(f["end"] for f in feats)
        gene_id = ",".join(f["gene_id"] for f in feats)
        g = {"gene": name, "gene_id": gene_id, "chrom": chrom, "start": start, "end": end}
        gm = np.zeros(len(poss), dtype=bool)
        for f in feats:
            gm |= (chroms == f["chrom"]) & (poss >= f["start"]) & (poss <= f["end"])
        gm &= ok
        nsnp = int(gm.sum())
        if nsnp == 0:
            results.append({**g, "n_snp": 0}); continue
        fgs = gene_fst(pg, ng, ps, ns, gm)
        fga = gene_fst(pg, ng, pa, na, gm & np.isfinite(pa))
        fsa = gene_fst(ps, ns, pa, na, gm & np.isfinite(pa))
        # PBS: T = -ln(1-Fst)
        def T(x):
            return -np.log(1 - min(max(x, 0), 0.999)) if np.isfinite(x) else np.nan
        Tgs, Tga, Tsa = T(fgs), T(fga), T(fsa)
        pbs_gilo = (Tgs + Tga - Tsa) / 2
        pbs_shum = (Tgs + Tsa - Tga) / 2
        mean_fst = np.nanmean(fst_gs[gm])
        max_delta = np.nanmax(delta[gm])
        n_floor = int(np.sum((delta[gm] >= DELTA_FLOOR) & (fst_gs[gm] >= FST_FLOOR)))
        # empirical p on the SAME statistic reported (ratio-of-sums gene F_ST), against
        # the ratio-of-sums background-window null (reviewer pass, 2026-11-03).
        emp_p = (np.sum(bg_win_fst >= fgs) + 1) / (len(bg_win_fst) + 1)
        results.append({**g, "n_snp": nsnp, "gene_fst_gs": fgs,
                        "mean_snp_fst": mean_fst, "max_delta": max_delta,
                        "n_snp_above_floor": n_floor, "pbs_gilo": pbs_gilo,
                        "pbs_shum": pbs_shum, "emp_p": emp_p})

    tested = [r for r in results if r.get("n_snp", 0) > 0]
    pvals = np.array([r["emp_p"] for r in tested])
    # Holm
    order = np.argsort(pvals); m = len(pvals)
    holm = np.empty(m); run_max = 0
    for rank, oi in enumerate(order):
        val = min(1.0, (m - rank) * pvals[oi]); run_max = max(run_max, val)
        holm[oi] = run_max
    bh = false_discovery_control(pvals, method="bh")
    for r, hp, bp_ in zip(tested, holm, bh):
        r["holm_p"] = hp; r["bh_p"] = bp_

    cols = ["gene", "gene_id", "chrom", "start", "end", "n_snp", "gene_fst_gs",
            "mean_snp_fst", "max_delta", "n_snp_above_floor", "pbs_gilo",
            "pbs_shum", "emp_p", "holm_p", "bh_p"]
    with TAB_OUT.open("w") as o:
        o.write("# Gilo-vs-Shum organ frequency contrast at GAME loci\n")
        o.write(f"# pops: Gilo n={len(idx['gilo'])}, Shum n={len(idx['shum'])}, "
                f"anguivi n={len(idx['anguivi'])} | floor delta>={DELTA_FLOOR} "
                f"F_ST>={FST_FLOOR} | background windows={len(bg_win_fst)} "
                f"(median F_ST={np.median(bg_win_fst):.4f})\n")
        o.write("\t".join(cols) + "\n")
        for r in sorted(results, key=lambda x: x.get("emp_p", 2)):
            o.write("\t".join(
                (f"{r[c]:.4f}" if isinstance(r.get(c), float) else str(r.get(c, "NA")))
                for c in cols) + "\n")
    print(f"wrote {TAB_OUT}")
    print("\nper-gene (sorted by empirical p):")
    print(f"{'gene':7s} {'nSNP':>5s} {'geneFst':>8s} {'maxDelta':>8s} "
          f"{'nFloor':>6s} {'PBSgilo':>8s} {'PBSshum':>8s} {'empP':>7s} "
          f"{'holm':>7s} {'BH':>7s}")
    for r in sorted(tested, key=lambda x: x["emp_p"]):
        print(f"{r['gene']:7s} {r['n_snp']:5d} {r['gene_fst_gs']:8.4f} "
              f"{r['max_delta']:8.3f} {r['n_snp_above_floor']:6d} "
              f"{r['pbs_gilo']:8.4f} {r['pbs_shum']:8.4f} {r['emp_p']:7.4f} "
              f"{r['holm_p']:7.4f} {r['bh_p']:7.4f}")

    np.save(ROOT / "results/source_data/_bg_win_fst_newloci.npy", bg_win_fst)
    game_bed.unlink(missing_ok=True); bg_regions.unlink(missing_ok=True)
    return results, tested


if __name__ == "__main__":
    main()
