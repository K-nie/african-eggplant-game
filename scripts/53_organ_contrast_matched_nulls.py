#!/usr/bin/env python
"""Paper 1 — SNP-count-matched empirical F_ST null + coding-burden null.

Two independent null models, both closing a caveat flagged in the earlier READMEs.

(1) SNP-count-matched F_ST null (replaces the fixed 5 kb-window null of README 12).
    README 12's empirical p compared each gene's *mean* per-SNP F_ST to the
    distribution of *mean* F_ST across evenly-spaced 5 kb windows — but those windows
    hold variable SNP counts, so the null's sampling variance does not match a gene
    with, say, 260 SNPs versus one with 45. Here the null for a gene with k passing
    SNPs is built from random **contiguous runs of k consecutive genome-wide SNPs**
    (LD-preserving), scored with the identical Bhatia/Hudson ratio-of-sums estimator,
    and the gene's ratio-of-sums F_ST(Gilo,Shum) is placed against that matched null.

(2) Coding-burden null. README 13/14 report the macrocarpon-branch coding-substitution
    burden per GAME family (GAME4 = 14 of 40 total). Longer proteins accrue more
    substitutions by chance, so the question is whether GAME4's burden exceeds what
    protein length alone predicts. The null distributes the observed total substitutions
    across families multinomially with probability proportional to each family's
    ungapped aethiopicum protein length, and asks how often a family reaches GAME4's
    observed count (and how concentrated the burden gets overall).

Inputs:
  results/cluster_pull/variants/reseq.snps.filtered.vcf.gz    panel VCF (54 samples)
  config/reseq_sample_groups.tsv                              sample -> group
  results/source_data/GAME_candidate_loci.bed                 GAME gene windows
  results/tables/Table_P1_lead_enzyme_variants.tsv            macrocarpon substitutions
  results/game_selection/_pathway/<FAM>/<FAM>.pep.aln.faa     per-family alignments

Outputs:
  results/tables/Table_P1_organ_contrast_matchednull.tsv   per-gene matched-null p
  results/tables/Table_P1_coding_burden_null.tsv           per-family burden null
  results/figures/Fig_P1_matched_nulls.{pdf,png}           2-panel figure
"""
from __future__ import annotations
import subprocess, csv, collections
from pathlib import Path
import numpy as np
from scipy.stats import false_discovery_control, binom

ROOT = Path(__file__).resolve().parents[1]
BCFTOOLS = Path.home() / "miniconda3/envs/eggplant-phase1/bin/bcftools"
VCF = ROOT / "results/cluster_pull/variants/reseq.snps.filtered.vcf.gz"
GROUPS = ROOT / "config/reseq_sample_groups.tsv"
BED = ROOT / "results/source_data/GAME_candidate_loci.bed"
VARIANTS = ROOT / "results/tables/Table_P1_lead_enzyme_variants.tsv"
PATHWAY = ROOT / "results/game_selection/_pathway"
TAB_FST = ROOT / "results/tables/Table_P1_organ_contrast_matchednull.tsv"
TAB_BURDEN = ROOT / "results/tables/Table_P1_coding_burden_null.tsv"
FIG_OUT = ROOT / "results/figures/Fig_P1_matched_nulls"

MIN_CALLED = 0.5
BG_WIN = 60_000        # contiguous background window width (bp) — hosts local LD
BG_SPACING = 3_000_000 # one background window every 3 Mb
N_MATCH = 10000        # matched-null replicates per gene
N_BURDEN = 100000      # multinomial replicates for the coding-burden null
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


def fst_persite(p1, n1, p2, n2):
    with np.errstate(invalid="ignore", divide="ignore"):
        num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
        den = p1 * (1 - p2) + p2 * (1 - p1)
    return num, den


def ros(num, den):
    d = np.nansum(den)
    return (np.nansum(num) / d) if d > 0 else np.nan


# ----------------------------------------------------------------------------- #
def matched_fst_null(idx, samples, genes, rng):
    # observed gene F_ST(Gilo,Shum) at the 11 loci
    game_bed = ROOT / "results/source_data/_game_regions_mn.tmp.bed"
    game_bed.write_text("".join(f"{g['chrom']}\t{g['start']}\t{g['end']}\n"
                                for g in genes))
    chroms, poss, gts = extract(game_bed, samples)
    game_bed.unlink(missing_ok=True)
    pg, ng = pop_freqs(gts, idx["gilo"])
    ps, ns = pop_freqs(gts, idx["shum"])
    ok = (ng >= 2 * len(idx["gilo"]) * MIN_CALLED) & \
         (ns >= 2 * len(idx["shum"]) * MIN_CALLED)
    # QC exclusion (reviewer pass, 2026-11-03): drop locus SNPs failing per-SNP QC
    # (scripts/60). Fail positions lie only within the 11 loci, so the genome-wide
    # matched-null background windows below are unaffected.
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
    num_gs, den_gs = fst_persite(pg, ng, ps, ns)

    obs = {}
    for g in genes:
        gm = (chroms == g["chrom"]) & (poss >= g["start"]) & (poss <= g["end"]) & ok
        k = int(gm.sum())
        f = np.clip(ros(num_gs[gm], den_gs[gm]), 0, None) if k else np.nan
        obs[g["gene"]] = (k, f)

    # contiguous background windows (LD-preserving), avoiding the GAME loci
    L = chrom_lengths()
    bg_bed = ROOT / "results/source_data/_bg_windows_mn.tmp.bed"
    windows = []
    with bg_bed.open("w") as o:
        for c in [f"chr{i}" for i in range(1, 13)]:
            if c not in L:
                continue
            start = BG_SPACING
            while start + BG_WIN < L[c]:
                s, e = start, start + BG_WIN
                overlaps = any(g["chrom"] == c and not (e < g["start"] or s > g["end"])
                               for g in genes)
                if not overlaps:
                    o.write(f"{c}\t{s}\t{e}\n")
                    windows.append((c, s, e))
                start += BG_SPACING
    bc, bp, bgts = extract(bg_bed, samples)
    bg_bed.unlink(missing_ok=True)
    bpg, bng = pop_freqs(bgts, idx["gilo"])
    bps, bns = pop_freqs(bgts, idx["shum"])
    bok = (bng >= 2 * len(idx["gilo"]) * MIN_CALLED) & \
          (bns >= 2 * len(idx["shum"]) * MIN_CALLED)
    bnum, bden = fst_persite(bpg, bng, bps, bns)

    # per-window ordered arrays of ok SNP (num, den), so a run of k consecutive SNPs
    # stays inside one window (one chromosome, ~60 kb of local LD)
    win_arrays = []
    for (c, s, e) in windows:
        m = (bc == c) & (bp >= s) & (bp <= e) & bok
        if m.sum() == 0:
            continue
        order = np.argsort(bp[m])
        win_arrays.append((bnum[m][order], bden[m][order]))
    print(f"background windows with SNPs: {len(win_arrays)}; "
          f"total background SNPs: {sum(len(w[0]) for w in win_arrays)}")

    rows = []
    for g in genes:
        k, f_obs = obs[g["gene"]]
        rec = {**g, "n_snp": k, "gene_fst_gs": f_obs}
        if k == 0 or not np.isfinite(f_obs):
            rows.append(rec); continue
        pool = [w for w in win_arrays if len(w[0]) >= k]
        if not pool:
            rec["emp_p_matched"] = np.nan; rows.append(rec); continue
        null = np.empty(N_MATCH)
        wsel = rng.integers(0, len(pool), size=N_MATCH)
        for i in range(N_MATCH):
            nm, dn = pool[wsel[i]]
            st = rng.integers(0, len(nm) - k + 1)
            null[i] = np.clip(ros(nm[st:st + k], dn[st:st + k]), 0, None)
        emp = (np.sum(null >= f_obs) + 1) / (N_MATCH + 1)
        rec["emp_p_matched"] = emp
        rec["null_median_fst"] = float(np.median(null))
        rec["null_p95_fst"] = float(np.percentile(null, 95))
        rows.append(rec)

    tested = [r for r in rows if r.get("n_snp", 0) > 0 and
              np.isfinite(r.get("emp_p_matched", np.nan))]
    pv = np.array([r["emp_p_matched"] for r in tested])
    m = len(pv); order = np.argsort(pv); holm = np.empty(m); run_max = 0
    for rank, oi in enumerate(order):
        val = min(1.0, (m - rank) * pv[oi]); run_max = max(run_max, val)
        holm[oi] = run_max
    bh = false_discovery_control(pv, method="bh")
    for r, hp, bp_ in zip(tested, holm, bh):
        r["holm_matched"] = hp; r["bh_matched"] = bp_

    cols = ["gene", "gene_id", "chrom", "n_snp", "gene_fst_gs", "null_median_fst",
            "null_p95_fst", "emp_p_matched", "holm_matched", "bh_matched"]
    with TAB_FST.open("w") as o:
        o.write("# SNP-count-matched empirical F_ST null (LD-preserving contiguous "
                "background runs)\n")
        o.write(f"# per gene: null = {N_MATCH} random contiguous runs of n_snp "
                f"genome-wide SNPs | Gilo n={len(idx['gilo'])} Shum n={len(idx['shum'])} "
                f"| seed={SEED}\n")
        o.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda x: x.get("emp_p_matched", 2)):
            o.write("\t".join(
                (f"{r[c]:.4f}" if isinstance(r.get(c), float) else str(r.get(c, "NA")))
                for c in cols) + "\n")
    print(f"wrote {TAB_FST}")
    return rows


# ----------------------------------------------------------------------------- #
def coding_burden_null(rng):
    counts = collections.Counter()
    with VARIANTS.open() as fh:
        for ln in fh:
            if ln.startswith("#") or ln.startswith("family\t"):
                continue
            counts[ln.split("\t")[0]] += 1

    def aeth_ungapped_len(fam):
        p = PATHWAY / fam / f"{fam}.pep.aln.faa"
        seqs = {}; name = None
        for ln in p.read_text().splitlines():
            if ln.startswith(">"):
                name = ln[1:].strip(); seqs[name] = []
            else:
                seqs[name].append(ln.strip())
        seqs = {k: "".join(v) for k, v in seqs.items()}
        aeth = next(k for k in seqs if "aeth" in k.lower())
        return len(seqs[aeth].replace("-", ""))

    # polarised families only: GAME18 has no torvum outgroup (README 13/14), so its
    # macrocarpon branch is not polarisable and it is excluded from the burden test.
    fams = ["GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11",
            "SGT1", "SGT2", "SGT3"]
    lens = np.array([aeth_ungapped_len(f) for f in fams], float)
    obs = np.array([counts.get(f, 0) for f in fams], int)
    total = int(obs.sum())
    p = lens / lens.sum()
    exp = total * p

    # multinomial simulation
    sim = rng.multinomial(total, p, size=N_BURDEN)          # (N, n_fam)
    ge = (sim >= obs[None, :]).mean(axis=0)                  # P(count >= observed)
    # overall concentration: is the burden more skewed than length predicts?
    obs_max = obs.max()
    p_maxconcentration = (sim.max(axis=1) >= obs_max).mean()
    obs_chisq = float(np.sum((obs - exp) ** 2 / exp))
    sim_chisq = np.sum((sim - exp[None, :]) ** 2 / exp[None, :], axis=1)
    p_chisq = (sim_chisq >= obs_chisq).mean()

    # closed-form binomial per family (independent check of the simulation tail)
    binom_p = np.array([binom.sf(o - 1, total, pi) for o, pi in zip(obs, p)])

    with TAB_BURDEN.open("w") as o:
        o.write("# Coding-burden null: macrocarpon-branch substitutions distributed "
                "multinomially with P(family) proportional to ungapped aethiopicum "
                "protein length\n")
        o.write(f"# total substitutions = {total} across {len(fams)} polarised "
                f"families (counts = Table 7 stated-rule sites = Table 6; GAME18 removed 2026-12-22) | sims={N_BURDEN} | "
                f"seed={SEED}\n")
        o.write(f"# overall: max-concentration P(any family >= {obs_max}) = "
                f"{p_maxconcentration:.5f} ; chi-square goodness-of-fit P = "
                f"{p_chisq:.5f} (obs chisq = {obs_chisq:.2f})\n")
        o.write("family\taeth_len\tobs_subs\texp_subs\tp_length_share\t"
                "sim_p_ge_obs\tbinom_p_ge_obs\n")
        for i, f in enumerate(fams):
            o.write(f"{f}\t{int(lens[i])}\t{obs[i]}\t{exp[i]:.2f}\t{p[i]:.4f}\t"
                    f"{ge[i]:.5f}\t{binom_p[i]:.5f}\n")
    print(f"wrote {TAB_BURDEN}")
    print(f"coding-burden: total={total}; GAME4 obs={obs[fams.index('GAME4')]} exp={exp[fams.index('GAME4')]:.2f} "
          f"sim_p={ge[fams.index('GAME4')]:.5f} binom_p={binom_p[fams.index('GAME4')]:.5f}; "
          f"max-concentration p={p_maxconcentration:.5f}; chi2 p={p_chisq:.5f}")
    return dict(fams=fams, lens=lens, obs=obs, exp=exp, ge=ge,
                p_maxconcentration=p_maxconcentration, p_chisq=p_chisq)


# ----------------------------------------------------------------------------- #
def make_figure(fst_rows, burden):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style = ROOT / "config/eggplant_pub.mplstyle"
    if style.exists():
        plt.style.use(str(style))
    plt.rcParams["font.family"] = "serif"  # Paper 1: Times New Roman (set by the shared mplstyle)

    # Reviewer pass (2026-11-03): S6 is now a SINGLE panel — the SNP-count-matched F_ST
    # null. The former coding-burden panel is dropped (the length/rate-aware concentration
    # nulls were removed from §3.7; the macrocarpon counts are reported descriptively only).
    fig, axA = plt.subplots(1, 1, figsize=(4.2, 4.0))

    # observed gene F_ST vs matched-null 95th percentile
    tested = [r for r in fst_rows if r.get("n_snp", 0) > 0 and
              np.isfinite(r.get("emp_p_matched", np.nan))]
    tested = sorted(tested, key=lambda r: r["gene_fst_gs"])
    labs = [r["gene"] for r in tested]
    yy = np.arange(len(tested))
    axA.barh(yy, [r["null_p95_fst"] for r in tested], color="0.8",
             height=0.7, label="matched-null 95th percentile")
    sig = [r["emp_p_matched"] < 0.05 for r in tested]
    cols = ["#D55E00" if s else "#0072B2" for s in sig]
    axA.scatter([r["gene_fst_gs"] for r in tested], yy, color=cols, s=26,
                zorder=3, label=r"observed gene $F_{ST}$")
    # empirical matched-null P beside each locus (data labels, 2026-12-23)
    xp = max(r["null_p95_fst"] for r in tested) + 0.015
    for r, y0 in zip(tested, yy):
        axA.text(xp, y0, f"P = {r['emp_p_matched']:.3f}", va="center", ha="left", fontsize=7)
    axA.set_xlim(0, xp + 0.11)
    axA.set_yticks(yy); axA.set_yticklabels(labs)
    axA.set_xlabel(r"gene $F_{ST}$ (Gilo, Shum)")
    axA.legend(fontsize=7, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG_OUT}.{ext}", dpi=300, bbox_inches="tight")
    print(f"wrote {FIG_OUT}.pdf / .png")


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

    rng = np.random.default_rng(SEED)
    fst_rows = matched_fst_null(idx, samples, genes, rng)
    burden = coding_burden_null(rng)
    make_figure(fst_rows, burden)


if __name__ == "__main__":
    main()
