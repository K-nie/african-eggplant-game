#!/usr/bin/env python3
"""Job 4b: minimum gene-level Gilo-Shum F_ST that the SNP-count-matched null (scripts/53) would call
significant after correction across the 11 loci, given each locus's SNP count.

Reproduces scripts/53 matched_fst_null() exactly (same functions imported from script 53, same
seed 20260921, same gene order, same RNG call sequence, same QC exclusion, full 50-accession panel
via config/reseq_sample_groups.tsv) while keeping every locus's 10,000-draw null. Self-check: the
reproduced emp_p_matched must equal results/tables/Table_P1_organ_contrast_matchednull.tsv.

Empirical p = (#null >= F + 1)/(N + 1), N = 10,000. Correction (script 53 reports both): Holm and
BH across the 11 loci. For a single locus to be the first discovery under either procedure, its p
must be <= 0.05/11 (Holm rank-1 bound; BH rank-1 bound), and with the other ten loci held at their
observed p (all >= 0.0857) neither procedure admits a looser bound for any locus -- computed below,
not assumed. Minimum significant F = the smallest F with #null>=F <= floor(p*(N+1) - 1).
"""
import importlib.util, json, pathlib, sys, csv
import numpy as np
from scipy.stats import false_discovery_control
ROOT = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("s53", ROOT / "scripts/53_organ_contrast_matched_nulls.py")
s53 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s53)
OUT = ROOT / "results/power_analysis"; OUT.mkdir(parents=True, exist_ok=True)

groups = s53.load_groups(); samples = s53.vcf_samples()
pos_of = {s: i for i, s in enumerate(samples)}
idx = {g: [pos_of[s] for s in groups[g] if s in pos_of] for g in ("gilo", "shum", "anguivi")}
genes = []
for ln in s53.BED.open():
    if ln.startswith("#"): continue
    c, s, e, name, gid, strand, glen = ln.rstrip("\n").split("\t")
    genes.append(dict(chrom=c, start=int(s), end=int(e), gene=name, gene_id=gid))
rng = np.random.default_rng(s53.SEED)

# --- identical to s53.matched_fst_null, but temp beds in OUT and nulls kept ---
game_bed = OUT / "_game_regions_mde.tmp.bed"
game_bed.write_text("".join(f"{g['chrom']}\t{g['start']}\t{g['end']}\n" for g in genes))
chroms, poss, gts = s53.extract(game_bed, samples); game_bed.unlink()
pg, ng = s53.pop_freqs(gts, idx["gilo"]); ps, ns = s53.pop_freqs(gts, idx["shum"])
ok = (ng >= 2 * len(idx["gilo"]) * s53.MIN_CALLED) & (ns >= 2 * len(idx["shum"]) * s53.MIN_CALLED)
qcf = ROOT / "results/source_data/organ_qc_fail_positions.tsv"
if qcf.exists():
    fail = {(l.split("\t")[0], int(l.split("\t")[1])) for l in qcf.read_text().splitlines() if l.strip()}
    ok = ok & np.array([(chroms[i], int(poss[i])) not in fail for i in range(len(poss))])
num_gs, den_gs = s53.fst_persite(pg, ng, ps, ns)
obs = {}
for g in genes:
    gm = (chroms == g["chrom"]) & (poss >= g["start"]) & (poss <= g["end"]) & ok
    k = int(gm.sum()); obs[g["gene"]] = (k, np.clip(s53.ros(num_gs[gm], den_gs[gm]), 0, None) if k else np.nan)
L = s53.chrom_lengths(); windows = []
bg_bed = OUT / "_bg_windows_mde.tmp.bed"
with bg_bed.open("w") as o:
    for c in [f"chr{i}" for i in range(1, 13)]:
        if c not in L: continue
        start = s53.BG_SPACING
        while start + s53.BG_WIN < L[c]:
            s_, e_ = start, start + s53.BG_WIN
            if not any(g["chrom"] == c and not (e_ < g["start"] or s_ > g["end"]) for g in genes):
                o.write(f"{c}\t{s_}\t{e_}\n"); windows.append((c, s_, e_))
            start += s53.BG_SPACING
bc, bp, bgts = s53.extract(bg_bed, samples); bg_bed.unlink()
bpg, bng = s53.pop_freqs(bgts, idx["gilo"]); bps, bns = s53.pop_freqs(bgts, idx["shum"])
bok = (bng >= 2 * len(idx["gilo"]) * s53.MIN_CALLED) & (bns >= 2 * len(idx["shum"]) * s53.MIN_CALLED)
bnum, bden = s53.fst_persite(bpg, bng, bps, bns)
win_arrays = []
for (c, s_, e_) in windows:
    m = (bc == c) & (bp >= s_) & (bp <= e_) & bok
    if m.sum() == 0: continue
    order = np.argsort(bp[m]); win_arrays.append((bnum[m][order], bden[m][order]))
N = s53.N_MATCH; nulls = {}; emp = {}
for g in genes:
    k, f_obs = obs[g["gene"]]
    if k == 0 or not np.isfinite(f_obs): continue
    pool = [w for w in win_arrays if len(w[0]) >= k]
    null = np.empty(N); wsel = rng.integers(0, len(pool), size=N)
    for i in range(N):
        nm, dn = pool[wsel[i]]; st = rng.integers(0, len(nm) - k + 1)
        null[i] = np.clip(s53.ros(nm[st:st + k], dn[st:st + k]), 0, None)
    nulls[g["gene"]] = null; emp[g["gene"]] = (np.sum(null >= f_obs) + 1) / (N + 1)

# --- self-check against the published table ---
pub = {r["gene"]: float(r["emp_p_matched"]) for r in csv.DictReader(
    (l for l in open(ROOT / "results/tables/Table_P1_organ_contrast_matchednull.tsv") if not l.startswith("#")), delimiter="\t")}
mism = {g: (round(emp[g], 4), pub[g]) for g in emp if abs(round(emp[g], 4) - pub[g]) > 1e-4}
assert not mism, f"reproduction mismatch: {mism}"
print("self-check: reproduced emp_p_matched == published table for all", len(emp), "loci")

# --- thresholds: p* needed per locus with the other ten held at their observed p ---
genes_t = list(emp); m = len(genes_t)
def holm_ok(pv, i):
    o = np.argsort(pv)
    for rank, oi in enumerate(o):
        if pv[oi] > 0.05 / (m - rank): return False
        if oi == i: return True
def bh_ok(pv, i):
    return false_discovery_control(pv, method="bh")[i] <= 0.05
def max_p(g, rule):
    """largest attainable empirical p for locus g that rule accepts (others fixed)."""
    base = np.array([emp[x] for x in genes_t]); i = genes_t.index(g)
    best = None
    for c in range(0, N + 1):                      # c = #null >= F ; p = (c+1)/(N+1)
        pv = base.copy(); pv[i] = (c + 1) / (N + 1)
        if (holm_ok if rule == "holm" else bh_ok)(pv, i): best = c
        else: break
    return best
rows = []
for g in genes_t:
    null = np.sort(nulls[g])[::-1]                  # descending
    k, f_obs = obs[g]
    rec = dict(gene=g, n_snp=k, obs_fst=float(f_obs), emp_p=emp[g],
               null_median=float(np.median(nulls[g])))
    for rule in ("holm", "bh"):
        c = max_p(g, rule)                           # need #null>=F <= c  <=>  F > null_desc[c]
        rec[f"{rule}_max_count"] = c
        rec[f"{rule}_p_threshold"] = (c + 1) / (N + 1)
        rec[f"{rule}_min_fst"] = float(null[c])      # F must strictly exceed this value
    c05 = int(np.floor(0.05 * (N + 1) - 1)); rec["uncorr_min_fst"] = float(null[c05])
    rows.append(rec)
with open(OUT / "fst_min_detectable.tsv", "w") as o:
    o.write("# Minimum gene-level Gilo-Shum F_ST significant at alpha=0.05 after Holm / BH across 11 loci,\n"
            "# from the SNP-count-matched null of scripts/53 (seed 20260921, 10,000 contiguous runs, 50-accession panel).\n"
            "# *_min_fst: F must strictly EXCEED this value; *_p_threshold: largest empirical p accepted with the other\n"
            "# ten loci held at their observed p. uncorr_min_fst: same at uncorrected p<=0.05.\n")
    cols = ["gene","n_snp","obs_fst","emp_p","null_median","holm_p_threshold","holm_min_fst","bh_p_threshold","bh_min_fst","uncorr_min_fst"]
    o.write("\t".join(cols) + "\n")
    for r in sorted(rows, key=lambda r: r["n_snp"]):
        o.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
for r in sorted(rows, key=lambda r: r["n_snp"]):
    print(f"{r['gene']:7s} n={r['n_snp']:4d} obsF={r['obs_fst']:.4f} p={r['emp_p']:.4f} | "
          f"Holm p<={r['holm_p_threshold']:.5f} F>{r['holm_min_fst']:.4f} | BH p<={r['bh_p_threshold']:.5f} F>{r['bh_min_fst']:.4f} | uncorr F>{r['uncorr_min_fst']:.4f}")
