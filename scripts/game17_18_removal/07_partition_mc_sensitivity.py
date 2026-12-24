#!/usr/bin/env python3
"""Monte-Carlo sensitivity of the organ-partition empirical P (9-locus set): the null draws of scripts/62
(nearest-20 SNP-count matching, 10,000 draws) repeated with 10 other seeds on the saved background pool and
observed units; and the GAME-class P (scripts/73 logic) over all unit orderings and 10 seeds."""
import csv, itertools, numpy as np, sys
def load(units_tsv, pool_tsv):
    units = list(csv.DictReader(open(units_tsv), delimiter="\t")); pool = list(csv.DictReader(open(pool_tsv), delimiter="\t"))
    return units, np.array([int(r["n_snp"]) for r in pool]), np.array([r["call"] != "none" for r in pool])
def emp_p(targets, obs, pool_n, pool_clean, seed, N=10000):
    rng = np.random.RandomState(seed); nc = np.empty(N, int)
    for d in range(N):
        c = 0
        for t in targets:
            order = np.argsort(np.abs(pool_n - t))[:20]; c += int(pool_clean[order[rng.randint(len(order))]])
        nc[d] = c
    return (np.sum(nc >= obs) + 1) / (N + 1)
rows = []
for panel, ut, pt in (("full", "results/tables/Table_P1_partition_null.tsv", "results/source_data/_partition_bg_pool.tsv"),
                      ("40acc", "results/game_selection/label_sensitivity_40acc/Table_partition_null_40.tsv",
                       "results/game_selection/label_sensitivity_40acc/_partition_bg_pool_40.tsv")):
    units, pn, pc = load(ut, pt)
    for label, sel in (("all_units", lambda u: True), ("GAME_class", lambda u: u["unit"] not in ("SGT1", "SGT2", "SGT3"))):
        us = [u for u in units if sel(u)]; obs = sum(u["clean_call"] != "none" for u in us)
        ps = [emp_p([int(u["n_snp"]) for u in perm], obs, pn, pc, s) for s in range(1, 11) for perm in [us]]
        if label == "GAME_class":
            ps += [emp_p([int(u["n_snp"]) for u in perm], obs, pn, pc, 20261103) for perm in itertools.permutations(us)]
        rows.append((panel, label, len(us), obs, min(ps), float(np.median(ps)), max(ps), sum(p < 0.05 for p in ps), len(ps)))
with open("results/game17_18_removal/partition_mc_sensitivity.tsv", "w") as fh:
    fh.write("panel\tset\tn_units\tobserved_clean\tP_min\tP_median\tP_max\tn_below_0.05\tn_runs\n")
    for r in rows: fh.write("\t".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n")
print(open("results/game17_18_removal/partition_mc_sensitivity.tsv").read())
