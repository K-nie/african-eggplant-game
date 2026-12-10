#!/usr/bin/env python
"""Paper 1 — gene-level organ-partition null, 40-ACCESSION label-concordant subset.
Path-only copy of 62_gene_level_partition_null.py: GROUPS=groups_40.tsv and the four
baseline thresholds switched to the 40-accession baseline (p90 Gilo=0.4926, Shum=0.3350;
median Gilo=0.0792, Shum=0.1136). Seed, draws, QC and estimator unchanged.


The branch-assignment reading ("the fruit crop loads onto SGT2, the leaf crop onto the
chr7 cluster") needs a null: how many RANDOM background genes load as cleanly onto one
organ branch as the GAME units do? If random genes load just as often, the partition is
not enriched at the GAME pathway and is descriptive only.

Design (matches the reviewer's spec):
  unit            a gene body +/-2 kb; the chr7 GAME1/2/6/11 block is collapsed to ONE
                  unit (one 0.51 Mb window); GAME7 (18.5 Mb from the cluster) and GAME17
                  (88 Mb away) are INDEPENDENT units (reported).
  background      random protein-coding genes, body +/-2 kb, EXCLUDING any gene within
                  +/-100 kb of a GAME locus. QC-filtered with the identical per-SNP
                  filters as the loci (ExcHet<1e-6, DP in [273,2182], MQ<40, MQ0F>0.10).
  statistic       per unit, ratio-of-sums Gilo/Shum/anguivi F_ST -> PBS_Gilo, PBS_Shum
                  (identical estimator to scripts 40/56); "loads cleanly on one branch"
                  = one branch PBS > genome-wide p90, the OTHER branch < genome-wide median
                  (p90 Gilo=0.4132, Shum=0.1558; median Gilo=0.0454, Shum=0.0473, from the
                  1002-window baseline, script 56).
  test            observed = # of the 8 GAME units that load cleanly. Null = draw 8
                  background genes MATCHED on QC-passed SNP count (nearest), 10,000 times,
                  count clean loaders each draw; empirical P = P(null >= observed).

Inputs : panel VCF, groups, corrected GAME bed, Saethiopicum_genes.gff3
Outputs: results/tables/Table_P1_partition_null.tsv   observed units + their calls
         results/tables/Table_P1_partition_null_summary.tsv  observed count, null mean, P
         results/source_data/_partition_bg_pool.tsv   background-gene pool PBS + nSNP
Tool: bcftools (eggplant-phase1). Stdlib + numpy.
"""
from __future__ import annotations
import subprocess, csv, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BCF = Path.home() / "miniconda3/envs/eggplant-phase1/bin/bcftools"
VCF = ROOT / "results/cluster_pull/variants/reseq.snps.filtered.vcf.gz"
GROUPS = ROOT / "results/game_selection/label_sensitivity_40acc/groups_40.tsv"
BED = ROOT / "results/source_data/GAME_candidate_loci.bed"
GFF = ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"
OUT_UNITS = ROOT / "results/game_selection/label_sensitivity_40acc/Table_partition_null_40.tsv"
OUT_SUMMARY = ROOT / "results/game_selection/label_sensitivity_40acc/Table_partition_null_summary_40.tsv"
OUT_POOL = ROOT / "results/game_selection/label_sensitivity_40acc/_partition_bg_pool_40.tsv"

FLANK = 2000
EXCLUDE = 100_000          # exclude background genes within +/-100 kb of a GAME locus
N_POOL = 3000              # random background genes sampled for the pool
N_NULL = 10000             # null draws
MIN_CALLED = 0.5
# baseline thresholds (script 56, 1002-window baseline)
P90_G, P90_S = 0.4926, 0.3350
MED_G, MED_S = 0.0792, 0.1136
# QC thresholds (script 60)
EXCHET_MIN, DP_LO, DP_HI, MQ_MIN, MQ0F_MAX = 1e-6, 273, 2182, 40.0, 0.10
RNG = np.random.RandomState(20261103)


def run(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def load_groups():
    g = {}
    for row in csv.DictReader(GROUPS.open(), delimiter="\t"):
        g.setdefault(row["group"], []).append(row["sample"])
    return g


def gt_altcount(gt):
    alt = tot = 0
    for x in gt.replace("|", "/").split("/"):
        if x in (".", ""):
            continue
        tot += 1
        alt += (x != "0")
    return alt, tot


def ros_fst(p1, n1, p2, n2, mask):
    num = (p1[mask] - p2[mask]) ** 2 - p1[mask] * (1 - p1[mask]) / (n1[mask] - 1) \
        - p2[mask] * (1 - p2[mask]) / (n2[mask] - 1)
    den = p1[mask] * (1 - p2[mask]) + p2[mask] * (1 - p1[mask])
    d = np.nansum(den)
    return (np.nansum(num) / d) if d > 0 else np.nan


def T(x):
    return -np.log(1 - min(max(x, 0.0), 0.999)) if np.isfinite(x) else np.nan


def pbs(fgs, fga, fsa):
    Tgs, Tga, Tsa = T(fgs), T(fga), T(fsa)
    return (Tgs + Tga - Tsa) / 2, (Tgs + Tsa - Tga) / 2


def clean_call(pg, ps):
    """fruit if Gilo>p90 & Shum<med; leaf if Shum>p90 & Gilo<med; else none."""
    if pg > P90_G and ps < MED_S:
        return "fruit"
    if ps > P90_S and pg < MED_G:
        return "leaf"
    return "none"


def extract_regions(regions_bed, samples, idx):
    """bcftools view+fill-tags+query over regions -> {region_tag: (pbs_g, pbs_s, nsnp)}
    keyed per-SNP then binned by caller to the supplied regions. Returns per-SNP arrays."""
    p1 = subprocess.Popen([str(BCF), "view", "-R", str(regions_bed), "-v", "snps",
                           "-m2", "-M2", str(VCF)], stdout=subprocess.PIPE)
    p2 = subprocess.Popen([str(BCF), "+fill-tags", "-", "--", "-t", "ExcHet"],
                          stdin=p1.stdout, stdout=subprocess.PIPE)
    p1.stdout.close()
    fmt = "%CHROM\t%POS\t%INFO/DP\t%INFO/MQ\t%INFO/MQ0F\t%INFO/ExcHet[\t%GT]\n"
    q = subprocess.Popen([str(BCF), "query", "-f", fmt, "-"], stdin=p2.stdout,
                         stdout=subprocess.PIPE, text=True)
    p2.stdout.close()
    chrom, pos, keep = [], [], []
    pg, ng, ps, ns, pa, na = [], [], [], [], [], []
    for ln in q.stdout:
        f = ln.rstrip("\n").split("\t")
        try:
            dp = float(f[2]); mq = float(f[3]); mq0 = float(f[4]); exc = float(f[5])
        except ValueError:
            dp = mq = mq0 = exc = float("nan")
        gts = f[6:]
        # QC
        ok = not ((exc == exc and exc < EXCHET_MIN) or (dp == dp and (dp < DP_LO or dp > DP_HI))
                  or (mq == mq and mq < MQ_MIN) or (mq0 == mq0 and mq0 > MQ0F_MAX))
        def freq(ids):
            a = t = 0
            for j in ids:
                x, y = gt_altcount(gts[j]); a += x; t += y
            return (a / t if t else np.nan), t
        g_p, g_n = freq(idx["gilo"]); s_p, s_n = freq(idx["shum"]); a_p, a_n = freq(idx["anguivi"])
        callok = (g_n >= 2 * len(idx["gilo"]) * MIN_CALLED) and (s_n >= 2 * len(idx["shum"]) * MIN_CALLED)
        chrom.append(f[0]); pos.append(int(f[1]))
        keep.append(ok and callok)
        pg.append(g_p); ng.append(g_n); ps.append(s_p); ns.append(s_n); pa.append(a_p); na.append(a_n)
    q.wait()
    A = lambda L: np.array(L, dtype=float)
    return (np.array(chrom), np.array(pos), np.array(keep, dtype=bool),
            A(pg), A(ng), A(ps), A(ns), A(pa), A(na))


def unit_pbs(sub):
    """sub = boolean mask selecting a unit's SNPs within the extracted arrays."""
    ch, po, keep, pg, ng, ps, ns, pa, na = EXT
    m = sub & keep
    nsnp = int(m.sum())
    if nsnp == 0:
        return np.nan, np.nan, 0
    fin_a = m & np.isfinite(pa)
    fgs = ros_fst(pg, ng, ps, ns, m)
    fga = ros_fst(pg, ng, pa, na, fin_a)
    fsa = ros_fst(ps, ns, pa, na, fin_a)
    pbg, pbs_ = pbs(fgs, fga, fsa)
    return pbg, pbs_, nsnp


def main():
    groups = load_groups()
    samples = run([str(BCF), "query", "-l", str(VCF)]).split()
    pos_of = {s: i for i, s in enumerate(samples)}
    idx = {g: [pos_of[s] for s in groups[g] if s in pos_of] for g in ("gilo", "shum", "anguivi")}

    # GAME loci (corrected bed, GAME4=chr10) + exclusion zones
    game = []
    for ln in BED.read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.split("\t"); game.append((f[0], int(f[1]), int(f[2]), f[3]))
    excl = [(c, s - EXCLUDE, e + EXCLUDE) for c, s, e, _ in game]

    # all genes from GFF
    genes = []
    for ln in GFF.read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 9 or f[2] != "gene":
            continue
        c, s, e = f[0], int(f[3]), int(f[4])
        if not c.startswith("chr"):
            continue
        if any(c == xc and not (e < xs or s > xe) for xc, xs, xe in excl):
            continue
        genes.append((c, max(1, s - FLANK), e + FLANK))
    print(f"background genes available (post-exclusion): {len(genes)}")
    pool_idx = RNG.choice(len(genes), size=min(N_POOL, len(genes)), replace=False)
    pool = [genes[i] for i in sorted(pool_idx)]

    # extract observed GAME units + chr7 cluster collapsed, and the background pool,
    # in ONE bcftools pass each
    global EXT
    # --- background pool ---
    bgbed = ROOT / "results/source_data/_partition_pool.tmp.bed"
    bgbed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in pool))
    EXT = extract_regions(bgbed, samples, idx)
    bgbed.unlink(missing_ok=True)
    ch = EXT[0]; po = EXT[1]
    pool_rows = []
    for (c, s, e) in pool:
        sub = (ch == c) & (po >= s) & (po <= e)
        pbg, pbs_, n = unit_pbs(sub)
        if n >= 5 and np.isfinite(pbg) and np.isfinite(pbs_):
            pool_rows.append((c, s, e, n, pbg, pbs_, clean_call(pbg, pbs_)))
    print(f"background pool with usable PBS (>=5 QC SNPs): {len(pool_rows)}")
    with OUT_POOL.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chrom", "start", "end", "n_snp", "pbs_gilo", "pbs_shum", "call"])
        for r in pool_rows:
            w.writerow([r[0], r[1], r[2], r[3], f"{r[4]:.4f}", f"{r[5]:.4f}", r[6]])
    pool_n = np.array([r[3] for r in pool_rows])
    pool_clean = np.array([r[6] != "none" for r in pool_rows])

    # --- observed GAME units ---
    # chr7 cluster = UNION of the four GAME gene+/-2kb windows (NOT the whole 0.51 Mb
    # span, which would pull in ~30 intergenic genes); GAME1/2/6/11.
    units = [("SGT2", [("chr9", 71909754, 71925082)]),
             ("chr7_cluster_GAME1_2_6_11", [("chr7", 97443850, 97449804),
                                            ("chr7", 97512049, 97517776),
                                            ("chr7", 97935492, 97942298),
                                            ("chr7", 97951506, 97958046)]),
             ("GAME7", [("chr7", 116426376, 116434181)]),
             ("GAME17", [("chr7", 9331161, 9336562)]),
             ("GAME4_chr10", [("chr10", 77050248, 77060843)]),
             ("SGT1", [("chr6", 4179758, 4196031)]),
             ("SGT3", [("chr11", 11958953, 11975734)]),
             ("GAME18", [("chr12", 7505885, 7511481)])]
    ubed = ROOT / "results/source_data/_partition_units.tmp.bed"
    ubed.write_text("".join(f"{c}\t{s}\t{e}\n" for _, regs in units for c, s, e in regs))
    EXT = extract_regions(ubed, samples, idx)
    ubed.unlink(missing_ok=True)
    ch = EXT[0]; po = EXT[1]
    obs = []
    for name, regs in units:
        sub = np.zeros(len(po), dtype=bool)
        for c, s, e in regs:
            sub |= (ch == c) & (po >= s) & (po <= e)
        pbg, pbs_, n = unit_pbs(sub)
        call = clean_call(pbg, pbs_)
        obs.append((name, n, pbg, pbs_, call))
    with OUT_UNITS.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["unit", "n_snp", "pbs_gilo", "pbs_shum", "clean_call"])
        for r in obs:
            w.writerow([r[0], r[1], f"{r[2]:.4f}", f"{r[3]:.4f}", r[4]])
    obs_clean = sum(1 for r in obs if r[4] != "none")
    obs_counts = [r[1] for r in obs]
    print("\nobserved GAME units:")
    for r in obs:
        print(f"  {r[0]:28s} nSNP={r[1]:4d}  PBS_G={r[2]:+.3f} PBS_S={r[3]:+.3f} -> {r[4]}")
    print(f"observed clean-loading units: {obs_clean} / {len(obs)}")

    # --- null: draw matched-SNP-count background genes ---
    null_counts = np.empty(N_NULL, dtype=int)
    for d in range(N_NULL):
        c = 0
        for target_n in obs_counts:
            j = int(np.argmin(np.abs(pool_n - target_n)
                              + RNG.rand(len(pool_n)) * 1e-6))  # nearest, random tie-break
            # draw among the nearest-20 by SNP count to avoid always picking the same gene
            order = np.argsort(np.abs(pool_n - target_n))[:20]
            j = order[RNG.randint(len(order))]
            c += int(pool_clean[j])
        null_counts[d] = c
    emp_p = (np.sum(null_counts >= obs_clean) + 1) / (N_NULL + 1)
    with OUT_SUMMARY.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["observed_clean_units", "n_units", "null_mean", "null_sd",
                    "null_p95", "empirical_p", "n_draws", "pool_size",
                    "pool_clean_frac"])
        w.writerow([obs_clean, len(obs), f"{null_counts.mean():.3f}",
                    f"{null_counts.std():.3f}", int(np.percentile(null_counts, 95)),
                    f"{emp_p:.4f}", N_NULL, len(pool_rows),
                    f"{pool_clean.mean():.4f}"])
    print(f"\nNULL: mean {null_counts.mean():.2f} clean units per matched draw "
          f"(sd {null_counts.std():.2f}, p95 {np.percentile(null_counts,95):.0f})")
    print(f"background pool clean-loading fraction: {pool_clean.mean():.3f}")
    print(f"observed {obs_clean} clean units -> empirical P = {emp_p:.4f}")


if __name__ == "__main__":
    main()
