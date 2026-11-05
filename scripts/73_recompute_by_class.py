#!/usr/bin/env python
"""Paper 1 (Option B) — recompute pathway-level statistics by ENZYME CLASS.

Decision (2026-11-03): SGT1/2/3 are UGT80 STEROL 3-beta-glucosyltransferases (SlSGT1/2/3), not
solanidine/glycoalkaloid UGTs. Keep them, but as a separate class. All pathway-level statistics
are recomputed for the GAME genes only, with the sterol GTs reported alongside.

  GAME      = GAME1, GAME2, GAME4, GAME6, GAME7, GAME11, GAME18   (GAME17 has no 4-taxon ortholog
              set -> absent from the selection supermatrix; it IS a partition-null unit)
  sterol GT = SGT1, SGT2, SGT3

This script does the LIGHT recomputes (arithmetic on already-computed per-family outputs); the
GAME-only supermatrix MG94 dN/dS + BUSTED/RELAX re-fit is a separate HyPhy job (cluster).

Recomputes:
  (1) BUSTED & RELAX harmonic-mean p (Wilson 2019) and Stouffer's Z, GAME-only vs sterol vs old all-10.
  (2) Organ-partition null, GAME units only (5 units), 10,000 matched-SNP draws from the SAVED
      background pool; sterol GTs reported separately. (No bcftools re-extraction: observed unit
      calls + pool are already saved by scripts/62.)
  (3) S. macrocarpon-branch substitution totals by class; GAME4 L220F/N337D flagged shared with
      S. aethiopicum PI 441895, A76 flagged recurrent.

Inputs  : results/game_selection/_pathway/perfamily_selection_summary.tsv
          results/tables/Table_P1_partition_null.tsv   (observed unit calls + nSNP)
          results/source_data/_partition_bg_pool.tsv   (background pool nSNP + call)
          results/tables/Table_P1_macrocarpon_substitutions.tsv
Outputs : results/tables/Table_P1_selection_by_class.tsv
          results/tables/Table_P1_partition_null_by_class.tsv
          results/tables/Table_P1_macrocarpon_substitutions_by_class.tsv
          results/tables/Table_P1_optionB_old_new.tsv      (every number old -> new)
"""
import csv, math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PERFAM = ROOT / "results/game_selection/_pathway/perfamily_selection_summary.tsv"
PNULL_UNITS = ROOT / "results/tables/Table_P1_partition_null.tsv"
POOL = ROOT / "results/source_data/_partition_bg_pool.tsv"
MACSUB = ROOT / "results/tables/Table_P1_macrocarpon_substitutions.tsv"
O_SEL = ROOT / "results/tables/Table_P1_selection_by_class.tsv"
O_PN  = ROOT / "results/tables/Table_P1_partition_null_by_class.tsv"
O_MS  = ROOT / "results/tables/Table_P1_macrocarpon_substitutions_by_class.tsv"
O_ON  = ROOT / "results/tables/Table_P1_optionB_old_new.tsv"

GAME = {"GAME1","GAME2","GAME4","GAME6","GAME7","GAME11","GAME18"}
STEROL = {"SGT1","SGT2","SGT3"}
GAME_UNITS = {"chr7_cluster_GAME1_2_6_11","GAME7","GAME17","GAME4_chr10","GAME18"}
RNG = np.random.RandomState(20261103)

def _phi(x):      # standard normal CDF
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))
def _phi_inv(p):  # inverse via bisection (no scipy dependency)
    lo, hi = -8.0, 8.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if _phi(mid) < p: lo = mid
        else: hi = mid
    return (lo + hi) / 2

def harmonic_mean_p(ps):
    ps = [p for p in ps if p == p]
    k = len(ps)
    return k / sum(1.0 / p for p in ps)       # unweighted HMP

def stouffer(ps):
    """One-sided Stouffer. small p = evidence; clamp p to (1e-6, 1-1e-6) so p=1 (GAME18 RELAX)
    gives a finite strongly-null z. Returns (Z, combined_p)."""
    ps = [min(max(p, 1e-6), 1 - 1e-6) for p in ps if p == p]
    k = len(ps)
    Z = sum(_phi_inv(1 - p) for p in ps) / math.sqrt(k)
    return Z, 1 - _phi(Z)


def load_perfam():
    rows = {}
    for r in csv.DictReader(PERFAM.open(), delimiter="\t"):
        rows[r["family"]] = {"relax_p": float(r["relax_p"]), "relax_k": float(r["relax_k"]),
                             "busted_p": float(r["busted_p"])}
    return rows


def recompute_selection(perfam):
    def agg(fams, key):
        ps = [perfam[f][key] for f in fams if f in perfam]
        hmp = harmonic_mean_p(ps)
        Z, cp = stouffer(ps)
        return len(ps), hmp, Z, cp
    sets = {"GAME_only": sorted(GAME & set(perfam)),
            "sterol_GT": sorted(STEROL & set(perfam)),
            "all_10_old": sorted(perfam)}
    out = {}
    for lab, fams in sets.items():
        for key, name in (("busted_p","BUSTED"), ("relax_p","RELAX")):
            k, hmp, Z, cp = agg(fams, key)
            out[(lab, name)] = (k, hmp, Z, cp, fams)
    with O_SEL.open("w") as fh:
        fh.write("# BUSTED/RELAX combined across families by class. HMP = unweighted harmonic-mean p (Wilson 2019).\n")
        fh.write("# Stouffer Z one-sided (small p=evidence); p clamped to (1e-6,1-1e-6) so p=1 (GAME18 RELAX) is finite.\n")
        fh.write("# Per-family p-values are from perfamily_selection_summary.tsv (unchanged). GAME17 has no 4-taxon set.\n")
        fh.write("set\ttest\tn_families\tharmonic_mean_p\tstouffer_Z\tstouffer_combined_p\tfamilies\n")
        for (lab, name), (k, hmp, Z, cp, fams) in out.items():
            fh.write(f"{lab}\t{name}\t{k}\t{hmp:.4f}\t{Z:.3f}\t{cp:.4f}\t{','.join(fams)}\n")
    return out


def recompute_partition():
    units = {}
    for r in csv.DictReader(PNULL_UNITS.open(), delimiter="\t"):
        units[r["unit"]] = {"n": int(r["n_snp"]), "call": r["clean_call"]}
    pool_n, pool_clean = [], []
    for r in csv.DictReader(POOL.open(), delimiter="\t"):
        pool_n.append(int(r["n_snp"])); pool_clean.append(r["call"] != "none")
    pool_n = np.array(pool_n); pool_clean = np.array(pool_clean)
    game_units = {u: units[u] for u in GAME_UNITS if u in units}
    obs_clean = sum(1 for u in game_units.values() if u["call"] != "none")
    targets = [u["n"] for u in game_units.values()]
    N = 10000
    nc = np.empty(N, int)
    for d in range(N):
        c = 0
        for t in targets:
            order = np.argsort(np.abs(pool_n - t))[:20]
            c += int(pool_clean[order[RNG.randint(len(order))]])
        nc[d] = c
    emp_p = (np.sum(nc >= obs_clean) + 1) / (N + 1)
    sterol = {u: units[u] for u in ("SGT1","SGT2","SGT3") if u in units}
    with O_PN.open("w") as fh:
        fh.write("# Organ-partition null, GAME units ONLY. Sterol GTs reported separately.\n")
        fh.write("# clean = one organ-branch PBS>genomewide p90 AND the other < median (scripts/56 thresholds).\n")
        fh.write(f"# GAME units ({len(game_units)}): " + ", ".join(f"{u}({v['call']})" for u,v in game_units.items()) + "\n")
        fh.write(f"# sterol GTs: " + ", ".join(f"{u}({v['call']})" for u,v in sterol.items()) + "\n")
        fh.write("metric\tvalue\n")
        fh.write(f"game_units\t{len(game_units)}\n")
        fh.write(f"observed_clean_GAME\t{obs_clean}\n")
        fh.write(f"null_mean\t{nc.mean():.3f}\n")
        fh.write(f"null_sd\t{nc.std():.3f}\n")
        fh.write(f"null_p95\t{int(np.percentile(nc,95))}\n")
        fh.write(f"empirical_p\t{emp_p:.4f}\n")
        fh.write(f"sterol_clean\t{sum(1 for v in sterol.values() if v['call']!='none')}\n")
        for u,v in sterol.items():
            fh.write(f"sterol_{u}\t{v['call']}\n")
    return {"game_units": len(game_units), "obs_clean": obs_clean, "null_mean": nc.mean(),
            "emp_p": emp_p, "sterol": sterol, "game_calls": game_units}


def recompute_macsub():
    rows = []
    for r in csv.DictReader((l for l in MACSUB.open() if not l.startswith("#")), delimiter="\t"):
        fam = r["family"]
        cls = "GAME" if fam in GAME else ("sterol_GT" if fam in STEROL else "?")
        rows.append((fam, cls, int(r["aeth_branch_sub"]), int(r["mac_branch_sub"]), r["note"]))
    game_mac = sum(m for _,c,_,m,_ in rows if c=="GAME")
    ster_mac = sum(m for _,c,_,m,_ in rows if c=="sterol_GT")
    with O_MS.open("w") as fh:
        fh.write("# S. macrocarpon-branch coding substitutions by enzyme class.\n")
        fh.write("# GAME4: of 13, positions 220 (L->F) and 337 (N->D) are SHARED with S. aethiopicum PI 441895\n")
        fh.write("#   (standing variation, ancestral in anguivi+tomato+potato); position 76 is RECURRENT (macro A->S, Gilo A->P).\n")
        fh.write("#   'N337D' corrected from 'N336D' (off-by-one). See Table_P1_game4_shared_sites.tsv.\n")
        fh.write("family\tclass\taeth_branch_sub\tmac_branch_sub\tnote\n")
        for fam,cls,a,m,note in sorted(rows, key=lambda x:(x[1]!="GAME", -x[3])):
            extra = ""
            if fam=="GAME4":
                extra = " [of 13: 220,337 shared w/ PI441895; 76 recurrent]"
            fh.write(f"{fam}\t{cls}\t{a}\t{m}\t{note}{extra}\n")
        fh.write(f"# TOTAL mac_branch_sub: GAME={game_mac}, sterol_GT={ster_mac}, all={game_mac+ster_mac}\n")
    return game_mac, ster_mac, rows


def main():
    perfam = load_perfam()
    sel = recompute_selection(perfam)
    pn = recompute_partition()
    gmac, smac, msrows = recompute_macsub()

    # ---- old -> new report ----
    ON = []
    def add(metric, old, new):
        ON.append((metric, str(old), str(new)))
    # selection combined
    for name in ("BUSTED","RELAX"):
        ko,hmo,Zo,cpo,_ = sel[("all_10_old",name)]
        kg,hmg,Zg,cpg,_ = sel[("GAME_only",name)]
        ks,hms,Zs,cps,_ = sel[("sterol_GT",name)]
        add(f"{name} harmonic-mean p (combined)", f"{hmo:.4f} (all {ko})", f"{hmg:.4f} (GAME {kg}); sterol {hms:.4f}")
        add(f"{name} Stouffer combined p",        f"{cpo:.4f} (all {ko})", f"{cpg:.4f} (GAME {kg}); sterol {cps:.4f}")
    # partition null
    add("Organ-partition null: units", "8 (5 GAME + 3 sterol)", f"{pn['game_units']} GAME units")
    add("Organ-partition null: observed clean units", "2 (SGT2 fruit + GAME7 leaf)",
        f"{pn['obs_clean']} (GAME7 leaf); sterol separate: SGT2 fruit, SGT1/SGT3 none")
    add("Organ-partition null: empirical P", "0.1291 (8 units, obs 2)",
        f"{pn['emp_p']:.4f} ({pn['game_units']} GAME units, obs {pn['obs_clean']}; null mean {pn['null_mean']:.2f})")
    # macsub
    add("S. macrocarpon-branch substitutions total", "39 (all families)",
        f"{gmac} GAME + {smac} sterol_GT = {gmac+smac}")
    add("GAME4 macrocarpon-branch substitutions", "13 (treated as macro-specific)",
        "13, of which 220 & 337 shared w/ PI441895 (standing var.), 76 recurrent -> 11 macro-specific")
    # supermatrix dN/dS (old values; new = pending cluster HyPhy re-fit on GAME-only supermatrix)
    add("Supermatrix MG94 dN/dS domesticated (Test)", "0.375 (all 10 families)", "PENDING cluster re-fit (GAME-only, 7 families)")
    add("Supermatrix MG94 dN/dS wild (Reference)", "0.342 (all 10 families)", "PENDING cluster re-fit (GAME-only)")
    add("Supermatrix RELAX K / p", "K=1.008, p=0.957 (all 10)", "PENDING cluster re-fit (GAME-only)")
    add("Supermatrix BUSTED p", "0.040 (all 10; pre-GAME4-correction, Aug)", "PENDING cluster re-fit (GAME-only, chr10-correct)")

    with O_ON.open("w") as fh:
        fh.write("# Option B: every pathway-level number that changes, old -> new. Supermatrix dN/dS rows pending the cluster HyPhy re-fit.\n")
        fh.write("metric\told\tnew\n")
        for m,o,n in ON:
            fh.write(f"{m}\t{o}\t{n}\n")

    # ---- console ----
    print("=== (1) SELECTION combined by class ===")
    print(f"{'set':11s} {'test':6s} {'k':>2s} {'HMP':>7s} {'Stouffer_Z':>10s} {'comb_p':>7s}")
    for (lab,name),(k,hmp,Z,cp,fams) in sel.items():
        print(f"{lab:11s} {name:6s} {k:>2d} {hmp:>7.4f} {Z:>10.3f} {cp:>7.4f}")
    print("\n=== (2) ORGAN-PARTITION NULL, GAME-only ===")
    print(f"  GAME units ({pn['game_units']}): " + ", ".join(f"{u}:{v['call']}" for u,v in pn['game_calls'].items()))
    print(f"  observed clean GAME units = {pn['obs_clean']}  -> empirical P = {pn['emp_p']:.4f} (null mean {pn['null_mean']:.2f})")
    print(f"  sterol GTs (separate): " + ", ".join(f"{u}:{v['call']}" for u,v in pn['sterol'].items()))
    print("\n=== (3) MACROCARPON SUBSTITUTIONS by class ===")
    print(f"  GAME = {gmac}, sterol_GT = {smac}, total = {gmac+smac}")
    for fam,cls,a,m,note in sorted(msrows, key=lambda x:(x[1]!='GAME',-x[3])):
        print(f"    {fam:7s} {cls:9s} mac={m:2d} aeth={a}")
    print("\n=== OLD -> NEW ===")
    for m,o,n in ON:
        print(f"  {m}\n      old: {o}\n      new: {n}")
    print(f"\nwrote {O_SEL.name}, {O_PN.name}, {O_MS.name}, {O_ON.name}")


if __name__ == "__main__":
    main()
