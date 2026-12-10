#!/usr/bin/env python3
"""
A3 (Gate A3) — Does the African-eggplant SGT1 tandem expansion show expression sub/neofunctionalisation?
Preregistered in 35_preregistration.md (A3) + amendment D2 (organ labels from metadata, aims unchanged).

H1: the 5 S. aethiopicum (and 5 S. anguivi) SGT1 copies PARTITION expression by organ, rather than all firing
    in one organ at equal dosage.
H0: the copies are expressed uniformly -- a single consensus SGT1 profile scaled by copy number (dosage-only);
    among-copy profile divergence arises from noise alone.

Test lineages: S. aethiopicum, S. anguivi (the expanded lineages, 5 copies each, >=4 organ-labelled libraries).
Controls (single-copy, within-dataset reference): S. macrocarpon (Solmac3_06g002520), S. torvum (Soltor1_06g002360).

Statistics (preregistered):
  (1) among-copy expression divergence = mean pairwise (1 - Spearman) of the copies' organ-mean profiles;
  (2) per-copy organ-specificity tau (Yanai) on the organ-mean profile;
  (3) organ-of-max expression per copy (H1 needs >=2 copies with a DISTINCT organ-of-max).
Null (preregistered): copies as i.i.d. noisy replicates of the species' single consensus SGT1 profile,
  library bootstrap x10,000; observed among-copy divergence compared to this uniform-dosage null (empirical p).
Decision: sub/neofunctionalisation SUPPORTED iff observed divergence > 95th null pct (p<0.05) AND >=2 distinct
  organ-of-max; else dosage-only.

Transform: log2(TPM+1) for all distance/correlation work (prereg global guardrail). Spearman is rank-based so
  the log vs linear choice does not affect divergence; tau is reported on linear organ-mean TPM (standard Yanai).
Organ labels: SRA LibraryName metadata (deviation D1), per Table_A1a_library_perlibrary.tsv.

Inputs : data/pangenome_expression/{Saet3,Sang8,Smac3,Stor1}_TPM_counts.csv
         results/phase1b_pangenome/{ortholog_members.json, Table_A1a_library_perlibrary.tsv}
Outputs: results/phase1b_pangenome/{a3_sgt1_subfunctionalization.json, Table_A3_sgt1_copy_profiles.tsv}
Tools  : python3 + numpy + scipy (env eggplant-phase1). Run 2026-11-14. Seed 20261114.
"""
import csv, io, json, sys, itertools, pathlib
import numpy as np
from scipy.stats import spearmanr

ROOT = pathlib.Path(__file__).resolve().parents[2]
EXPR = ROOT / "data" / "pangenome_expression"
RES  = ROOT / "results" / "phase1b_pangenome"
RNG  = np.random.default_rng(20261114)
NPERM = 10000

COPIES = {
 "Saethiopicum": ("Saet3", ['Solaet3_06g003140','Solaet3_06g003160','Solaet3_06g003180','Solaet3_06g003190','Solaet3_06g003210']),
 "Sanguivi":     ("Sang8", ['Solang8_06g003170','Solang8_06g003190','Solang8_06g003200','Solang8_06g003210','Solang8_06g003230']),
 "Smacrocarpon": ("Smac3", ['Solmac3_06g002520']),
 "Storvum":      ("Stor1", ['Soltor1_06g002360']),
}
TEST = ["Saethiopicum", "Sanguivi"]

def load_tpm(tpref, genes):
    """Return (library_names, {gene -> np.array over libraries}) for the requested genes."""
    path = EXPR / f"{tpref}_TPM_counts.csv"
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split(",")
        libs = header            # first row = library names (no gene-col header); data rows have gene id in col 0
        want = {g: None for g in genes}
        for line in fh:
            f = line.rstrip("\n").split(",")
            gid = f[0]
            if gid in want:
                want[gid] = np.array([float(x) for x in f[1:]], float)
    # libs has len = ncols; data rows have gene + ncols values -> align: header may be missing the gene-col label
    # so values length == len(libs). Confirm.
    for g, v in want.items():
        if v is None: raise SystemExit(f"{g} not found in {path}")
        if len(v) != len(libs): raise SystemExit(f"{g}: {len(v)} vals vs {len(libs)} libs in {path}")
    return libs, want

# organ label per library (metadata), from the per-library table
raw = [l for l in open(RES / "Table_A1a_library_perlibrary.tsv") if not l.startswith("#")]
perlib = list(csv.DictReader(io.StringIO("".join(raw)), delimiter="\t"))
ORGAN = {r["library"]: (r["metadata_organ"] or None) for r in perlib}

def organ_profiles(libs, vecs, genes):
    """copy x organ matrix of MEAN log2(TPM+1); and linear organ-mean for tau. Excludes libs with no metadata organ."""
    org_of = [ORGAN.get(l) for l in libs]
    organs = sorted({o for o in org_of if o})
    log = {g: np.log2(vecs[g] + 1.0) for g in genes}
    prof_log = np.zeros((len(genes), len(organs)))
    prof_lin = np.zeros((len(genes), len(organs)))
    for ci, g in enumerate(genes):
        for oi, o in enumerate(organs):
            idx = [i for i, oo in enumerate(org_of) if oo == o]
            prof_log[ci, oi] = log[g][idx].mean()
            prof_lin[ci, oi] = vecs[g][idx].mean()
    return organs, prof_log, prof_lin, org_of, log

def mean_pairwise_1msp(mat):
    """mean over row pairs of (1 - Spearman rho)."""
    n = mat.shape[0]
    if n < 2: return np.nan
    ds = []
    for i, j in itertools.combinations(range(n), 2):
        rho = spearmanr(mat[i], mat[j]).correlation
        if rho is None or np.isnan(rho): rho = 0.0
        ds.append(1.0 - rho)
    return float(np.mean(ds))

def tau_yanai(x):
    x = np.asarray(x, float); mx = x.max()
    if mx <= 0 or len(x) < 2: return np.nan
    return float(np.sum(1.0 - x / mx) / (len(x) - 1))

results = {}
tbl_rows = []
for sp in COPIES:
    tpref, genes = COPIES[sp]
    libs, vecs = load_tpm(tpref, genes)
    organs, plog, plin, org_of, log = organ_profiles(libs, vecs, genes)
    taus = [tau_yanai(plin[ci]) for ci in range(len(genes))]
    omax = [organs[int(np.argmax(plog[ci]))] for ci in range(len(genes))]
    for ci, g in enumerate(genes):
        tbl_rows.append([sp, g, len(libs), len(organs), round(taus[ci],3), omax[ci]] +
                        [round(plog[ci,oi],3) for oi in range(len(organs))] + [";".join(organs)])
    rec = dict(species=sp, tpref=tpref, n_copies=len(genes), n_libs=len(libs), organs=organs,
               per_copy_tau=[round(t,3) for t in taus], organ_of_max=omax,
               n_distinct_organ_of_max=len(set(omax)))
    if sp in TEST and len(genes) >= 2:
        obs = mean_pairwise_1msp(plog)
        # consensus per-library profile (dosage-only H0): mean across copies at each library (log scale)
        logmat = np.vstack([log[g] for g in genes])          # copies x libs
        consensus = logmat.mean(axis=0)                      # per-library consensus
        nlib = len(libs)
        org_idx = {o: [i for i, oo in enumerate(org_of) if oo == o] for o in organs}
        base_orgmean = {o: consensus[org_idx[o]].mean() for o in organs}
        null = np.empty(NPERM)
        for it in range(NPERM):
            pseudo = np.zeros((len(genes), len(organs)))
            for c in range(len(genes)):
                bs = RNG.integers(0, nlib, nlib)             # library bootstrap (resample with replacement)
                bs_org = [org_of[i] for i in bs]
                bs_val = consensus[bs]
                for oi, o in enumerate(organs):
                    sel = [k for k, oo in enumerate(bs_org) if oo == o]
                    pseudo[c, oi] = bs_val[sel].mean() if sel else base_orgmean[o]
            null[it] = mean_pairwise_1msp(pseudo)
        p = (np.sum(null >= obs) + 1) / (NPERM + 1)
        supported = bool(p < 0.05 and rec["n_distinct_organ_of_max"] >= 2)
        rec.update(observed_divergence=round(obs,4), null_p=round(float(p),4),
                   null_mean=round(float(null.mean()),4), null_95pct=round(float(np.percentile(null,95)),4),
                   distinct_organ_of_max_ge2=rec["n_distinct_organ_of_max"]>=2,
                   decision="sub/neofunctionalisation SUPPORTED" if supported else "DOSAGE-ONLY (H0 not rejected)")
    results[sp] = rec

# write per-copy profile table
with open(RES / "Table_A3_sgt1_copy_profiles.tsv", "w") as fh:
    fh.write("# A3 SGT1 per-copy organ-mean expression profiles (mean log2(TPM+1)); organ labels from SRA metadata (D1).\n")
    fh.write("# tau = Yanai organ-specificity on linear organ-mean TPM. organ_of_max from the log2 profile.\n")
    fh.write("species\tcopy\tn_libs\tn_organs\ttau\torgan_of_max\tprofile_log2_by_organ...\torgans\n")
    for r in tbl_rows:
        fh.write("\t".join(str(x) for x in r) + "\n")
json.dump(results, open(RES / "a3_sgt1_subfunctionalization.json", "w"), indent=2)

# console report
print("=== A3 — SGT1 tandem-copy expression sub/neofunctionalisation ===")
for sp in COPIES:
    r = results[sp]
    tag = "TEST" if sp in TEST else "CONTROL (single-copy)"
    print(f"\n[{tag}] {sp}  ({r['n_copies']} copies, {r['n_libs']} libs, organs={r['organs']})")
    print(f"  per-copy tau: {r['per_copy_tau']}")
    print(f"  organ-of-max per copy: {r['organ_of_max']}  -> {r['n_distinct_organ_of_max']} distinct")
    if 'observed_divergence' in r:
        print(f"  observed among-copy divergence (mean 1-Spearman): {r['observed_divergence']}")
        print(f"  uniform-dosage null: mean {r['null_mean']}, 95th pct {r['null_95pct']}, empirical p = {r['null_p']}")
        print(f"  DECISION: {r['decision']}")
