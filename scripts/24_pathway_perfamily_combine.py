#!/usr/bin/env python3
"""Assemble the per-family GAME/SGT selection battery into one reportable table.

Reads each family's RELAX + BUSTED JSON, pulls the LRT p-values (and the RELAX
relaxation parameter k, kept only for the record -- never interpreted when the
LRT is non-significant), then combines the per-family p's two ways that tolerate
dependence and do not let a single locus dominate: the harmonic-mean p (Wilson
2019) and Stouffer's Z. Benjamini-Hochberg FDR is reported alongside the raw
per-family p's. This is the design statistical-genetics signed off on as the
defensible pathway-level statement, in place of the single concatenate p.
"""
import json, glob, os, math

BASE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "results/game_selection/_pathway")


def norm_sf(z):
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def norm_isf(p):  # inverse survival, bisection (stdlib only)
    lo, hi = -40.0, 40.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if norm_sf(mid) > p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def bh_fdr(pairs):  # [(name, p)] -> {name: q}
    m = len(pairs)
    ordered = sorted(pairs, key=lambda x: x[1])
    q = {}
    prev = 1.0
    for i in range(m - 1, -1, -1):
        name, p = ordered[i]
        val = min(prev, p * m / (i + 1))
        q[name] = val
        prev = val
    return q


def relax_vals(path):
    j = json.load(open(path))
    tr = j["test results"]
    return tr.get("p-value"), tr.get("relaxation or intensification parameter")


def busted_p(path):
    j = json.load(open(path))
    return j["test results"].get("p-value")


def main():
    rows = []
    for fd in sorted(glob.glob(f"{BASE}/*/")):
        fam = os.path.basename(fd.rstrip("/"))
        rj, bj = f"{fd}/{fam}.RELAX.json", f"{fd}/{fam}.BUSTED.json"
        if not (os.path.exists(rj) and os.path.exists(bj)):
            continue
        rp, rk = relax_vals(rj)
        bp = busted_p(bj)
        rows.append({"family": fam, "relax_p": rp, "relax_k": rk, "busted_p": bp})

    if not rows:
        print("no per-family JSONs found"); return

    relax_q = bh_fdr([(r["family"], r["relax_p"]) for r in rows])
    busted_q = bh_fdr([(r["family"], r["busted_p"]) for r in rows])

    def combine(key):
        ps = [max(min(r[key], 1 - 1e-12), 1e-300) for r in rows]
        n = len(ps)
        hmp = n / sum(1.0 / p for p in ps)          # harmonic-mean p
        z = sum(norm_isf(p) for p in ps) / math.sqrt(n)
        stouffer = norm_sf(z)
        return hmp, stouffer

    out = os.path.join(BASE, "perfamily_selection_summary.tsv")
    with open(out, "w") as fh:
        fh.write("family\trelax_p\trelax_q_BH\trelax_k\tbusted_p\tbusted_q_BH\n")
        for r in rows:
            fh.write(f"{r['family']}\t{r['relax_p']:.4g}\t{relax_q[r['family']]:.4g}\t"
                     f"{r['relax_k']:.3g}\t{r['busted_p']:.4g}\t{busted_q[r['family']]:.4g}\n")
    print(f"wrote {out}\n")

    hdr = f"{'family':10} {'RELAX p':>9} {'RELAX q':>9} {'RELAX k':>10} {'BUSTED p':>9} {'BUSTED q':>9}"
    print(hdr); print("-" * len(hdr))
    for r in rows:
        print(f"{r['family']:10} {r['relax_p']:9.4g} {relax_q[r['family']]:9.4g} "
              f"{r['relax_k']:10.3g} {r['busted_p']:9.4g} {busted_q[r['family']]:9.4g}")

    r_hmp, r_st = combine("relax_p")
    b_hmp, b_st = combine("busted_p")
    print("\ncombined across families (dependence-robust):")
    print(f"  RELAX  harmonic-mean p = {r_hmp:.4g}   Stouffer p = {r_st:.4g}")
    print(f"  BUSTED harmonic-mean p = {b_hmp:.4g}   Stouffer p = {b_st:.4g}")


if __name__ == "__main__":
    main()
