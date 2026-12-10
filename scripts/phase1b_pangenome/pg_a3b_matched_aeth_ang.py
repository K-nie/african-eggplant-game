#!/usr/bin/env python3
"""
A3 follow-up (deviation D3) — matched S. aethiopicum vs S. anguivi SGT1 comparison.
ADDED robustness test (not a change to the A3 rule/verdict).

The SGT1 arrays are 1:1 orthologous (cross-species CDS identity ~99.9-100%):
  aeth 140<->ang 170, 160<->190, 180<->200, 190<->210, 210<->230.
(a) orthology established by cross-species CDS identity (reciprocal best) + array order.
(b) restrict to the COMMON organ set (cotyledon, flower, hypocotyl, leaf; anguivi has no apex library).
(c) per orthologous copy pair: Spearman of the two species' organ-mean profiles;
    bootstrap (libraries resampled WITHIN organ, 10,000x) of divergence_aeth - divergence_ang, 95% CI.

MAPPABILITY CAVEAT (reported, not acted on): per-copy TPM is STAR v2.7.5c (Benoit 2025), no stated multimapping
policy; copies up to 99.9% identical and 2/5 per lineage effectively silent -> per-copy values among near-identical/
silent copies are not read-resolvable. This test inherits that caveat.

Tools: python3 + numpy + scipy (env eggplant-phase1). Seed 20261114.
"""
import csv, io, json, itertools, pathlib
import numpy as np
from scipy.stats import spearmanr

ROOT = pathlib.Path(__file__).resolve().parents[2]
EXPR = ROOT / "data" / "pangenome_expression"
RES  = ROOT / "results" / "phase1b_pangenome"
RNG  = np.random.default_rng(20261114)
NBOOT = 10000
COMMON = ["cotyledon", "flower", "hypocotyl", "leaf"]

AE = ['Solaet3_06g003140','Solaet3_06g003160','Solaet3_06g003180','Solaet3_06g003190','Solaet3_06g003210']
AN = ['Solang8_06g003170','Solang8_06g003190','Solang8_06g003200','Solang8_06g003210','Solang8_06g003230']
ORTHO = list(zip(AE, AN))   # 140-170,160-190,180-200,190-210,210-230

raw = [l for l in open(RES / "Table_A1a_library_perlibrary.tsv") if not l.startswith("#")]
ORG = {r["library"]: r["metadata_organ"] for r in csv.DictReader(io.StringIO("".join(raw)), delimiter="\t")}

def load(tpref, genes):
    path = EXPR / f"{tpref}_TPM_counts.csv"
    libs = open(path).readline().rstrip("\n").split(",")
    vals = {g: None for g in genes}
    for line in open(path):
        f = line.rstrip("\n").split(",")
        if f[0] in vals: vals[f[0]] = np.array([float(x) for x in f[1:]])
    org = [ORG.get(l) for l in libs]
    # keep only libs whose organ is in COMMON
    keep = [i for i, o in enumerate(org) if o in COMMON]
    org = [org[i] for i in keep]
    vals = {g: np.log2(vals[g][keep] + 1.0) for g in genes}   # log2(TPM+1)
    return org, vals

def organ_means(org, vec, organs):
    return np.array([vec[[i for i, o in enumerate(org) if o == oo]].mean() for oo in organs])

def among_copy_div(org, vals, genes, organs):
    prof = np.vstack([organ_means(org, vals[g], organs) for g in genes])
    ds = []
    for i, j in itertools.combinations(range(len(genes)), 2):
        rho = spearmanr(prof[i], prof[j]).correlation
        ds.append(1.0 - (0.0 if rho is None or np.isnan(rho) else rho))
    return float(np.mean(ds)), prof

org_ae, val_ae = load("Saet3", AE)
org_an, val_an = load("Sang8", AN)

div_ae, prof_ae = among_copy_div(org_ae, val_ae, AE, COMMON)
div_an, prof_an = among_copy_div(org_an, val_an, AN, COMMON)

# (c1) per orthologous pair: cross-species Spearman of organ profiles
pair_corr = []
for (a, b), pa, pb in zip(ORTHO, prof_ae, prof_an):
    rho = spearmanr(pa, pb).correlation
    pair_corr.append(dict(aeth=a.split("_")[-1], ang=b.split("_")[-1],
                          spearman=None if rho is None or np.isnan(rho) else round(float(rho), 3),
                          aeth_profile=[round(x,2) for x in pa], ang_profile=[round(x,2) for x in pb]))

# (c2) bootstrap of div_aeth - div_ang (libraries resampled within organ)
def boot_div(org, vals, genes):
    idx_by_o = {o: np.array([i for i, oo in enumerate(org) if oo == o]) for o in COMMON}
    prof = np.zeros((len(genes), len(COMMON)))
    for oi, o in enumerate(COMMON):
        ii = idx_by_o[o]; bs = ii[RNG.integers(0, len(ii), len(ii))]
        for ci, g in enumerate(genes):
            prof[ci, oi] = vals[g][bs].mean()
    ds = [1.0 - (lambda r: 0.0 if r is None or np.isnan(r) else r)(spearmanr(prof[i], prof[j]).correlation)
          for i, j in itertools.combinations(range(len(genes)), 2)]
    return float(np.mean(ds))

diff = np.array([boot_div(org_ae, val_ae, AE) - boot_div(org_an, val_an, AN) for _ in range(NBOOT)])
ci = (round(float(np.percentile(diff, 2.5)), 3), round(float(np.percentile(diff, 97.5)), 3))

out = dict(common_organs=COMMON, divergence_aeth=round(div_ae,3), divergence_ang=round(div_an,3),
           observed_diff=round(div_ae-div_an,3), boot_diff_mean=round(float(diff.mean()),3),
           boot_diff_95CI=ci, boot_crosses_zero=bool(ci[0] <= 0 <= ci[1]),
           orthologous_pairs=pair_corr)
json.dump(out, open(RES / "a3b_matched_aeth_ang.json", "w"), indent=2)

print("=== A3 follow-up (D3): matched aeth-vs-ang SGT1, common organs =", COMMON, "===")
print(f"among-copy divergence: aeth {div_ae:.3f}, ang {div_an:.3f}; observed diff {div_ae-div_an:+.3f}")
print(f"bootstrap (within-organ, {NBOOT}x) diff mean {diff.mean():+.3f}, 95% CI {ci}  -> crosses zero: {out['boot_crosses_zero']}")
print("\nper-orthologous-pair cross-species Spearman of organ profiles:")
for p in pair_corr:
    print(f"  aeth {p['aeth']} <-> ang {p['ang']}: rho={p['spearman']}  aeth_prof={p['aeth_profile']} ang_prof={p['ang_profile']}")
