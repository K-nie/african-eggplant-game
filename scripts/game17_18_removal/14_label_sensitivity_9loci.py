#!/usr/bin/env python3
"""Full (50-accession) vs label-concordant (40-accession) per-locus summary for the 9-locus set, same columns as the
11-locus label_sensitivity_11loci.csv (which had no committed producer). Status = elevated(<call>) if the
baseline-standardized call is fruit/leaf, else background. Written next to the 40-acc tables and copied to
results/game17_18_removal/; the old 11-locus CSV (tracked copy: results/supp_reconciliation_2026-12-03/
item5_label_sensitivity_11loci.csv) is compared column by column."""
import csv, shutil
L = "results/game_selection/label_sensitivity_40acc"
def rd(p): return {r["gene"]: r for r in csv.DictReader((l for l in open(p) if not l.startswith("#")), delimiter="\t")}
oc, pb, mn = rd("results/tables/Table_P1_organ_contrast.tsv"), rd("results/tables/Table_P1_pbs_standardized.tsv"), rd("results/tables/Table_P1_organ_contrast_matchednull.tsv")
oc4, pb4, mn4 = rd(f"{L}/Table_organ_contrast_40.tsv"), rd(f"{L}/Table_pbs_standardized_40.tsv"), rd(f"{L}/Table_matchednull_40.tsv")
old = {r["gene"]: r for r in csv.DictReader(open("results/supp_reconciliation_2026-12-03/item5_label_sensitivity_11loci.csv"))}
st = lambda c: f"elevated({c})" if c in ("fruit", "leaf") else "background"
cols = list(next(iter(old.values())).keys())
rows = []
for g in old:
    if g not in oc: continue
    r = dict(gene=g, chrom=oc[g]["chrom"], fst_full=oc[g]["gene_fst_gs"], fst_40=oc4[g]["gene_fst_gs"],
             pbs_gilo_full=oc[g]["pbs_gilo"], pbs_gilo_40=oc4[g]["pbs_gilo"], pbs_shum_full=oc[g]["pbs_shum"], pbs_shum_40=oc4[g]["pbs_shum"],
             empp_bg_full=oc[g]["emp_p"], empp_bg_40=oc4[g]["emp_p"], empp_matched_full=mn[g]["emp_p_matched"], empp_matched_40=mn4[g]["emp_p_matched"],
             call_full=pb[g]["call"], call_40=pb4[g]["call"], status_full=st(pb[g]["call"]), status_40=st(pb4[g]["call"]))
    r["status_change"] = "same" if r["status_full"] == r["status_40"] else "CHANGED"
    rows.append(r)
out = f"{L}/label_sensitivity_9loci.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n"); w.writeheader(); w.writerows(rows)
shutil.copy(out, "results/game17_18_removal/label_sensitivity_9loci.csv")
diffs = [(r["gene"], c, old[r["gene"]][c], r[c]) for r in rows for c in cols if old[r["gene"]][c] != r[c]]
with open("results/game17_18_removal/label_sensitivity_11_vs_9.tsv", "w") as fh:
    fh.write("gene\tcolumn\told_11loci\tnew_9loci\n"); [fh.write("\t".join(d) + "\n") for d in diffs]
for d in diffs: print("\t".join(d))
