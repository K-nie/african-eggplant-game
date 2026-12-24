#!/usr/bin/env python
"""Paper 1 — genome-wide-baseline-standardized PBS for the organ-frequency contrast.

Identifiability problem this addresses
--------------------------------------
Raw per-gene PBS_Gilo vs PBS_Shum is read as "which organ's branch pulled away from
wild". But the wild outgroup (anguivi, n=4) sits genome-wide NEARER Shum than Gilo:
genome-wide F_ST(Shum,anguivi) < F_ST(Gilo,anguivi). So the PBS baseline is already
PBS_Gilo >> PBS_Shum EVERYWHERE, independent of any locus-specific signal. Raw PBS
therefore confounds locus-specific divergence with this fixed baseline tilt.

Fix: express each locus's branch PBS against the GENOME-WIDE baseline distribution of
the SAME branch, computed over the identical background windows used for the
organ-contrast empirical-p null (script 40). A branch is "elevated" only if it exceeds
its OWN genome-wide baseline — not relative to the other branch.

Matches script 40 EXACTLY
-------------------------
Same background window scheme: evenly-spaced 5 kb windows, one per 1 Mb across
chr1..12, keeping windows with >= 10 called SNPs (defined by the Gilo+Shum
call/finite criterion). This reproduces the 1,002-window set in
results/source_data/_bg_win_fst.npy (median Gilo-Shum window F_ST = 0.0782);
the script validates that reproduction with np.allclose before proceeding.

Within each of those 1,002 windows it additionally computes all THREE pairwise
Hudson/Bhatia ratio-of-sums F_ST (Gilo-Shum, Gilo-anguivi, Shum-anguivi), then the
per-window PBS for each branch with the identical estimator used per gene in script 40:
  T = -ln(1 - clip(F_ST, 0, 0.999));  anguivi = outgroup
  PBS_Gilo = (T_GS + T_Ga - T_Sa)/2
  PBS_Shum = (T_GS + T_Sa - T_Ga)/2
These per-window PBS values ARE the genome-wide PBS baseline distribution per branch.

Inputs
------
  results/cluster_pull/variants/reseq.snps.filtered.vcf.gz   panel VCF (54 samples)
  config/reseq_sample_groups.tsv                             sample -> group (reused)
  results/tables/Table_P1_organ_contrast.tsv                 per-locus raw PBS (reused)
  results/source_data/_bg_win_fst.npy                        1,002-window GS null (validate)

Outputs
-------
  results/tables/Table_P1_pbs_standardized.tsv       per-locus raw + standardized PBS
  results/figures/Fig_P1_pbs_standardized.{pdf,png}  loci vs baseline per branch
  results/source_data/_bg_win_pbs_baseline.npz       per-window 3-pair F_ST + PBS arrays
"""
from __future__ import annotations
import subprocess, csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BCFTOOLS = Path.home() / "miniconda3/envs/eggplant-phase1/bin/bcftools"
VCF = ROOT / "results/cluster_pull/variants/reseq.snps.filtered.vcf.gz"
GROUPS = ROOT / "results/game_selection/label_sensitivity_40acc/groups_40.tsv"
CONTRAST = ROOT / "results/game_selection/label_sensitivity_40acc/Table_organ_contrast_40.tsv"
BG_NPY = ROOT / "results/game_selection/label_sensitivity_40acc/_bg_win_fst_40.npy"
TAB_OUT = ROOT / "results/game_selection/label_sensitivity_40acc/Table_pbs_standardized_40.tsv"
FIG_OUT = ROOT / "results/game_selection/label_sensitivity_40acc/Fig_pbs_standardized_40"
NPZ_OUT = ROOT / "results/game_selection/label_sensitivity_40acc/_bg_win_pbs_baseline_40.npz"

# ---- identical to script 40 ----
BG_WIN = 5000            # background window width (bp)
BG_SPACING = 1_000_000   # one background window every 1 Mb
BG_MIN_SNPS = 10         # minimum SNPs for a background window to count
MIN_CALLED = 0.5         # min fraction of called alleles per pop per SNP

# ---- exceedance threshold for the baseline-referenced call ----
ELEV_PCTL = 0.90         # a branch is "elevated" if its locus PBS exceeds >= 90% of
                         # genome-wide baseline windows for that branch (top decile)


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


def hudson_fst_persite(p1, n1, p2, n2):
    """Bhatia/Hudson per-site F_ST numerator and denominator (allele-based)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
        den = p1 * (1 - p2) + p2 * (1 - p1)
    return num, den


def ros(num, den, mask):
    """Ratio-of-sums F_ST over a boolean mask (unbiased for unequal n)."""
    d = np.nansum(den[mask])
    return (np.nansum(num[mask]) / d) if d > 0 else np.nan


def T(x):
    """PBS branch-length transform, identical clip to script 40."""
    return -np.log(1 - min(max(x, 0), 0.999)) if np.isfinite(x) else np.nan


def load_contrast_loci():
    """Per-locus raw PBS from the organ-contrast table (reuse, don't recompute)."""
    loci = []
    with CONTRAST.open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = None
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            if header is None:
                header = row
                continue
            d = dict(zip(header, row))
            loci.append(dict(gene=d["gene"], gene_id=d["gene_id"], chrom=d["chrom"],
                             n_snp=int(d["n_snp"]),
                             pbs_gilo=float(d["pbs_gilo"]),
                             pbs_shum=float(d["pbs_shum"])))
    return loci


def main():
    groups = load_groups()
    samples = vcf_samples()
    pos_of = {s: i for i, s in enumerate(samples)}
    idx = {g: [pos_of[s] for s in groups[g] if s in pos_of]
           for g in ("gilo", "shum", "anguivi")}
    print("populations:", {g: len(v) for g, v in idx.items()})

    # ---- background windows: EXACTLY script 40's scheme ----
    L = chrom_lengths()
    bg_regions = ROOT / "results/game_selection/label_sensitivity_40acc/_bg_regions_pbs_40.tmp.bed"
    with bg_regions.open("w") as o:
        for c in [f"chr{i}" for i in range(1, 13)]:
            if c not in L:
                continue
            start = BG_SPACING
            while start + BG_WIN < L[c]:
                o.write(f"{c}\t{start}\t{start + BG_WIN}\n")
                start += BG_SPACING
    bc, bp, bgts = extract(bg_regions, samples)
    bg_regions.unlink(missing_ok=True)
    print(f"background SNPs extracted: {len(bp)}")

    bpg, bng = pop_freqs(bgts, idx["gilo"])
    bps, bns = pop_freqs(bgts, idx["shum"])
    bpa, bna = pop_freqs(bgts, idx["anguivi"])

    # Gilo+Shum call filter — identical to script 40 (anguivi NOT in the filter)
    bok = (bng >= 2 * len(idx["gilo"]) * MIN_CALLED) & \
          (bns >= 2 * len(idx["shum"]) * MIN_CALLED)

    # per-SNP numerator/denominator for all three pairs
    num_gs, den_gs = hudson_fst_persite(bpg, bng, bps, bns)
    num_ga, den_ga = hudson_fst_persite(bpg, bng, bpa, bna)
    num_sa, den_sa = hudson_fst_persite(bps, bns, bpa, bna)

    # per-SNP Gilo-Shum F_ST exactly as script 40 (for window definition + validation)
    with np.errstate(invalid="ignore", divide="ignore"):
        bfst_gs = np.where(den_gs > 0, np.clip(num_gs / den_gs, 0, None), np.nan)

    # finite-anguivi SNP masks (mirror gene-level `gm & np.isfinite(pa)`)
    fin_a = np.isfinite(bpa)

    # ---- build the 1,002 windows + the three per-window ratio-of-sums F_ST ----
    win_gs, win_ga, win_sa = [], [], []
    win_meanfst_gs = []   # window-MEAN of per-SNP F_ST, to validate vs _bg_win_fst.npy
    win_tag = []          # (chrom, window_id) for provenance
    for c in [f"chr{i}" for i in range(1, 13)]:
        cm = (bc == c) & bok & np.isfinite(bfst_gs)      # script-40 window membership
        if cm.sum() == 0:
            continue
        wids_all = bp // BG_SPACING
        for w in np.unique(wids_all[cm]):
            in_win = (bc == c) & (wids_all == w)          # all SNPs in this 5 kb window
            member = in_win & bok & np.isfinite(bfst_gs)  # the >=10 count SNPs
            if member.sum() < BG_MIN_SNPS:
                continue
            # Gilo-Shum ratio-of-sums over the Gilo+Shum-passing SNPs
            gs_mask = in_win & bok
            # anguivi-pair ratio-of-sums: Gilo+Shum-passing AND finite anguivi
            a_mask = in_win & bok & fin_a
            f_gs = ros(num_gs, den_gs, gs_mask)
            f_ga = ros(num_ga, den_ga, a_mask)
            f_sa = ros(num_sa, den_sa, a_mask)
            win_gs.append(f_gs); win_ga.append(f_ga); win_sa.append(f_sa)
            win_meanfst_gs.append(np.nanmean(bfst_gs[member]))
            win_tag.append((c, int(w)))

    win_gs = np.array(win_gs); win_ga = np.array(win_ga); win_sa = np.array(win_sa)
    win_meanfst_gs = np.array(win_meanfst_gs)
    print(f"windows reproduced: {len(win_gs)}  "
          f"(mean-F_ST median = {np.median(win_meanfst_gs):.4f})")

    # ---- genome-wide AGGREGATE PBS (pooled ratio-of-sums over all background SNPs) ----
    # This is the single whole-genome branch estimate; it is what the identifiability
    # note means by "the genome-wide baseline is PBS_Gilo >> PBS_Shum EVERYWHERE".
    gs_all = bok
    a_all = bok & fin_a
    agg_fgs = ros(num_gs, den_gs, gs_all)
    agg_fga = ros(num_ga, den_ga, a_all)
    agg_fsa = ros(num_sa, den_sa, a_all)
    agg_pbs_gilo = (T(agg_fgs) + T(agg_fga) - T(agg_fsa)) / 2
    agg_pbs_shum = (T(agg_fgs) + T(agg_fsa) - T(agg_fga)) / 2
    print(f"GENOME-WIDE AGGREGATE F_ST (pooled ros over background SNPs): "
          f"Gilo-Shum={agg_fgs:.4f}  Gilo-anguivi={agg_fga:.4f}  Shum-anguivi={agg_fsa:.4f}")
    print(f"GENOME-WIDE AGGREGATE PBS: Gilo={agg_pbs_gilo:.4f}  Shum={agg_pbs_shum:.4f} "
          f"(ratio {agg_pbs_gilo/agg_pbs_shum:.2f}:1)")

    # ---- VALIDATION GATE: must match the saved 1,002-window GS null exactly ----
    # Reviewer pass (2026-11-03): script 40 now saves the per-window RATIO-OF-SUMS
    # Gilo-Shum F_ST (the estimator the empirical p is taken on), not the window MEAN.
    # Validate the reproduced ratio-of-sums windows (win_gs) against that saved null;
    # identical window scheme => identical values. (win_meanfst_gs is retained above
    # only as a provenance print.)
    saved = np.load(BG_NPY)
    assert len(win_gs) == len(saved), \
        f"window count mismatch: {len(win_gs)} vs saved {len(saved)}"
    assert np.allclose(np.sort(win_gs), np.sort(saved), atol=1e-9), \
        "ratio-of-sums window F_ST does not match saved _bg_win_fst.npy — scheme drifted"
    print(f"VALIDATION OK: reproduced {len(win_gs)} ratio-of-sums windows match "
          f"_bg_win_fst.npy (median {np.median(saved):.4f})")

    # ---- per-window PBS baseline (identical estimator to per-gene) ----
    pbs_gilo_win = np.array([(T(g) + T(a) - T(s)) / 2
                             for g, a, s in zip(win_gs, win_ga, win_sa)])
    pbs_shum_win = np.array([(T(g) + T(s) - T(a)) / 2
                             for g, a, s in zip(win_gs, win_ga, win_sa)])

    # baseline = windows where all three F_ST (hence both PBS branches) are finite
    base_ok = np.isfinite(pbs_gilo_win) & np.isfinite(pbs_shum_win)
    base_gilo = pbs_gilo_win[base_ok]
    base_shum = pbs_shum_win[base_ok]
    med_gilo = float(np.median(base_gilo)); iqr_gilo = np.percentile(base_gilo, [25, 75])
    med_shum = float(np.median(base_shum)); iqr_shum = np.percentile(base_shum, [25, 75])
    mean_gilo = float(np.mean(base_gilo)); mean_shum = float(np.mean(base_shum))
    p90_gilo = float(np.percentile(base_gilo, 100 * ELEV_PCTL))
    p90_shum = float(np.percentile(base_shum, 100 * ELEV_PCTL))
    print(f"baseline windows with all 3 F_ST finite: {base_ok.sum()} / {len(base_ok)}")
    print(f"PBS baseline Gilo: median={med_gilo:.4f} mean={mean_gilo:.4f} "
          f"IQR=[{iqr_gilo[0]:.4f},{iqr_gilo[1]:.4f}] p{int(ELEV_PCTL*100)}={p90_gilo:.4f}")
    print(f"PBS baseline Shum: median={med_shum:.4f} mean={mean_shum:.4f} "
          f"IQR=[{iqr_shum[0]:.4f},{iqr_shum[1]:.4f}] p{int(ELEV_PCTL*100)}={p90_shum:.4f}")
    print(f"per-window mean tilt Gilo:Shum = {mean_gilo/mean_shum:.2f}:1 ; "
          f"p{int(ELEV_PCTL*100)} tilt = {p90_gilo/p90_shum:.2f}:1")

    # ---- save per-window baseline arrays for provenance ----
    NPZ_OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez(NPZ_OUT,
             win_chrom=np.array([t[0] for t in win_tag]),
             win_id=np.array([t[1] for t in win_tag]),
             fst_gilo_shum=win_gs, fst_gilo_anguivi=win_ga, fst_shum_anguivi=win_sa,
             pbs_gilo_win=pbs_gilo_win, pbs_shum_win=pbs_shum_win,
             win_meanfst_gs=win_meanfst_gs,
             agg_fst_gilo_shum=agg_fgs, agg_fst_gilo_anguivi=agg_fga,
             agg_fst_shum_anguivi=agg_fsa,
             agg_pbs_gilo=agg_pbs_gilo, agg_pbs_shum=agg_pbs_shum)
    print(f"wrote {NPZ_OUT}")

    # ---- per-locus standardized PBS + baseline-referenced call ----
    loci = load_contrast_loci()

    def standardize(val, base):
        pctl = float(np.mean(base < val))          # fraction of baseline windows exceeded
        dev = float(val - np.median(base))         # deviation above baseline median
        return pctl, dev

    rows = []
    for lo in loci:
        pg, ps = lo["pbs_gilo"], lo["pbs_shum"]
        pctl_g, dev_g = standardize(pg, base_gilo)
        pctl_s, dev_s = standardize(ps, base_shum)
        gilo_elev = pctl_g >= ELEV_PCTL
        shum_elev = pctl_s >= ELEV_PCTL
        if gilo_elev and not shum_elev:
            call = "fruit"
        elif shum_elev and not gilo_elev:
            call = "leaf"
        elif gilo_elev and shum_elev:
            call = "fruit" if pctl_g >= pctl_s else "leaf"
        else:
            call = "baseline-level"
        rows.append(dict(**lo, base_med_gilo=med_gilo, base_med_shum=med_shum,
                         pctl_gilo=pctl_g, dev_gilo=dev_g,
                         pctl_shum=pctl_s, dev_shum=dev_s,
                         gilo_elev=gilo_elev, shum_elev=shum_elev, call=call))

    # order fruit (by Gilo pctl desc), then leaf (by Shum pctl desc), then baseline
    order_key = {"fruit": 0, "leaf": 1, "baseline-level": 2}
    rows.sort(key=lambda r: (order_key[r["call"]],
                             -(r["pctl_gilo"] if r["call"] == "fruit" else r["pctl_shum"])))

    cols = ["gene", "gene_id", "chrom", "n_snp", "pbs_gilo", "pbs_shum",
            "base_med_gilo", "base_med_shum", "pctl_gilo", "dev_gilo",
            "pctl_shum", "dev_shum", "gilo_elev", "shum_elev", "call"]
    with TAB_OUT.open("w") as o:
        o.write("# Genome-wide-baseline-standardized PBS at the nine GAME/SGT loci\n")
        o.write(f"# baseline = per-window PBS over {base_ok.sum()} background windows "
                f"(5 kb/1 Mb, >=10 SNPs; same windows as _bg_win_fst.npy) | "
                f"Gilo n={len(idx['gilo'])} Shum n={len(idx['shum'])} "
                f"anguivi n={len(idx['anguivi'])}\n")
        o.write(f"# PBS baseline median: Gilo={med_gilo:.4f} (IQR {iqr_gilo[0]:.4f}-"
                f"{iqr_gilo[1]:.4f}), Shum={med_shum:.4f} (IQR {iqr_shum[0]:.4f}-"
                f"{iqr_shum[1]:.4f}) | elevated = locus PBS exceeds >= "
                f"{int(ELEV_PCTL*100)}% of baseline windows (p{int(ELEV_PCTL*100)} "
                f"Gilo={p90_gilo:.4f}, Shum={p90_shum:.4f})\n")
        o.write(f"# baseline tilt (Gilo>Shum, the confound corrected): per-window mean "
                f"Gilo={mean_gilo:.4f} vs Shum={mean_shum:.4f} ({mean_gilo/mean_shum:.2f}:1); "
                f"genome-wide aggregate (pooled ros) PBS Gilo={agg_pbs_gilo:.4f} vs "
                f"Shum={agg_pbs_shum:.4f} ({agg_pbs_gilo/agg_pbs_shum:.2f}:1); "
                f"aggregate F_ST Gilo-anguivi={agg_fga:.4f} > Shum-anguivi={agg_fsa:.4f}; "
                f"distribution is right-skewed so the median does not carry the tilt\n")
        o.write("# pctl = fraction of baseline windows the locus PBS exceeds; "
                "dev = locus PBS - baseline median; call vs each branch's OWN baseline\n")
        o.write("\t".join(cols) + "\n")
        for r in rows:
            vals = []
            for c in cols:
                v = r[c]
                if isinstance(v, bool):
                    vals.append("yes" if v else "no")
                elif isinstance(v, float):
                    vals.append(f"{v:.4f}")
                else:
                    vals.append(str(v))
            o.write("\t".join(vals) + "\n")
    print(f"wrote {TAB_OUT}")

    print("\nper-locus standardized PBS (baseline-referenced call):")
    hdr = (f"{'gene':7s} {'PBSg':>7s} {'PBSs':>7s} {'pctlG':>6s} {'devG':>7s} "
           f"{'pctlS':>6s} {'devS':>7s}  call")
    print(hdr)
    for r in rows:
        print(f"{r['gene']:7s} {r['pbs_gilo']:7.3f} {r['pbs_shum']:7.3f} "
              f"{r['pctl_gilo']:6.3f} {r['dev_gilo']:7.3f} "
              f"{r['pctl_shum']:6.3f} {r['dev_shum']:7.3f}  {r['call']}")

    make_figure(base_gilo, base_shum, med_gilo, med_shum, mean_gilo, mean_shum,
                p90_gilo, p90_shum, rows)
    return rows, med_gilo, med_shum


def make_figure(base_gilo, base_shum, med_gilo, med_shum, mean_gilo, mean_shum,
                p90_gilo, p90_shum, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style = ROOT / "config/eggplant_pub.mplstyle"
    if style.exists():
        plt.style.use(str(style))
    plt.rcParams["font.family"] = "serif"  # Paper 1: Times New Roman (set by the shared mplstyle)

    # Okabe-Ito colourblind-safe: fruit orange, leaf blue, baseline grey
    col = {"fruit": "#D55E00", "leaf": "#0072B2", "baseline-level": "#999999"}

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, 3.6), sharex=True, sharey=False)
    bins = np.linspace(-0.1, 0.6, 46)   # shared x so the Gilo>Shum tilt is visible

    def panel(ax, base, loci_vals, med, mean, p90):
        # genome-wide baseline distribution as a grey histogram (density)
        ax.hist(base, bins=bins, color="0.80", edgecolor="0.6", linewidth=0.3,
                density=True, zorder=1)
        ax.axvline(med, color="0.35", lw=0.8, ls="--", zorder=2)
        ax.axvline(mean, color="0.55", lw=0.8, ls="-", zorder=2)
        ax.axvline(p90, color="0.35", lw=0.8, ls=":", zorder=2)
        ymax = ax.get_ylim()[1]
        ax.text(med, ymax * 0.99, "median", fontsize=5, color="0.35",
                ha="center", va="top")
        ax.text(mean, ymax * 0.88, "mean", fontsize=5, color="0.55",
                ha="center", va="top")
        ax.text(p90, ymax * 0.70, f"p{int(ELEV_PCTL*100)}", fontsize=5, color="0.35",
                ha="center", va="top")
        # stagger locus markers across a few y-levels so labels don't collide
        levels = np.linspace(ymax * 0.18, ymax * 0.58, 6)
        order = np.argsort([v for v, _, _ in loci_vals])
        for rank, i in enumerate(order):
            v, gene, call = loci_vals[i]
            y = levels[rank % len(levels)]
            ax.plot([v, v], [0, y], color=col[call], lw=0.7, zorder=3)
            ax.scatter([v], [y], color=col[call], s=16, zorder=4,
                       edgecolor="white", linewidth=0.3)
            ax.annotate(gene, (v, y), xytext=(2, 2), textcoords="offset points",
                        fontsize=5, color=col[call], rotation=0, va="bottom", ha="left")

    loci_g = [(r["pbs_gilo"], r["gene"], r["call"]) for r in rows]
    loci_s = [(r["pbs_shum"], r["gene"], r["call"]) for r in rows]
    panel(axA, base_gilo, loci_g, med_gilo, mean_gilo, p90_gilo)
    panel(axB, base_shum, loci_s, med_shum, mean_shum, p90_shum)

    axA.set_xlabel("PBS$_{Gilo}$ (fruit branch)")
    axB.set_xlabel("PBS$_{Shum}$ (leaf branch)")
    axA.set_ylabel("genome-wide baseline density")
    axB.set_ylabel("genome-wide baseline density")

    # lowercase bold panel letters (global figure rule), no figure title
    axA.text(-0.02, 1.02, "a", transform=axA.transAxes, fontweight="bold",
             fontsize=10, va="bottom", ha="right")
    axB.text(-0.02, 1.02, "b", transform=axB.transAxes, fontweight="bold",
             fontsize=10, va="bottom", ha="right")

    # legend for the call colours
    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=col[k],
                      markersize=5, label=lab)
               for k, lab in [("fruit", "fruit (Gilo elevated)"),
                              ("leaf", "leaf (Shum elevated)"),
                              ("baseline-level", "baseline-level")]]
    axA.legend(handles=handles, fontsize=5, loc="upper right", frameon=False)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG_OUT}.{ext}", bbox_inches="tight")
    print(f"wrote {FIG_OUT}.pdf / .png")


if __name__ == "__main__":
    main()
