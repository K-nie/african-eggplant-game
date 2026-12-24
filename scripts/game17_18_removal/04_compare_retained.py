#!/usr/bin/env python3
"""Reproduction check: for each regenerated per-locus table, rows of the 9 retained loci must equal the committed
(HEAD) rows in every locus-intrinsic column; columns that depend on the locus set (multiple-testing corrections,
pooled statistics) are reported as changed. Writes results/game17_18_removal/retained_locus_check.tsv."""
import csv, io, subprocess, sys
ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
BASE = sys.argv[1] if len(sys.argv) > 1 else "cb3a0c0"
FILES = sys.argv[2:] or ["results/tables/Table_P1_organ_contrast.tsv", "results/tables/Table_P1_organ_contrast_bootstrap.tsv",
    "results/tables/Table_P1_organ_contrast_matchednull.tsv", "results/tables/Table_P1_pbs_standardized.tsv",
    "results/tables/Table_P1_organ_qc_per_locus.tsv", "results/tables/Table_P1_coding_burden_null.tsv",
    "results/tables/Table_P1_partition_null.tsv"]
DROP = ("GAME17", "GAME18")
def read(text):
    lines = [l for l in text.splitlines() if l and not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))
out = []
for f in FILES:
    old = read(subprocess.run(["git", "-C", ROOT, "show", f"{BASE}:{f}"], capture_output=True, text=True).stdout)
    new = read(open(f"{ROOT}/{f}").read())
    if not old or not new: out.append((f, "-", "-", "unreadable", "", "")); continue
    key = list(old[0].keys())[0]
    o = {r[key]: r for r in old}; n = {r[key]: r for r in new}
    for k in o:
        if k not in n:
            out.append((f, k, "-", "row removed" if any(d in k for d in DROP) else "ROW MISSING", "", "")); continue
        for c in o[k]:
            if c in n[k] and o[k][c] != n[k][c]:
                out.append((f, k, c, "changed", o[k][c], n[k][c]))
    for k in n:
        if k not in o: out.append((f, k, "-", "row added", "", ""))
with open(f"{ROOT}/results/game17_18_removal/retained_locus_check.tsv", "w") as fh:
    fh.write("file\trow\tcolumn\tstatus\told\tnew\n")
    for r in out: fh.write("\t".join(map(str, r)) + "\n")
for r in out: print("\t".join(map(str, r)))
