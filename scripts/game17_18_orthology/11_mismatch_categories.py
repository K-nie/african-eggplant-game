#!/usr/bin/env python3
"""Task 3: overlap of the two mismatch categories in the S. aethiopicum label-choice audit (chain C = paper numbers).
best hit outside any collinear block = LOCAL_DISTANT == UNRESOLVED (the best-hit copy has no MCScanX partner);
share an orthogroup = same_orthogroup == True (OrthoFinder Results_Aug19)."""
import csv, collections
F = "results/phase1b_pangenome/Table_A5c_margins.tsv"
rows = [r for r in csv.DictReader((l for l in open(F) if not l.startswith("#")), delimiter="\t") if r["mismatch"] == "True"]
c = collections.Counter((r["LOCAL_DISTANT"] == "UNRESOLVED", r["same_orthogroup"] == "True") for r in rows)
out = {"mismatches": len(rows), "outside_block": c[(True, True)] + c[(True, False)], "same_orthogroup": c[(True, True)] + c[(False, True)],
       "both": c[(True, True)], "outside_block_only": c[(True, False)], "same_orthogroup_only": c[(False, True)], "neither": c[(False, False)]}
with open("results/game17_18_orthology/task3/mismatch_categories.tsv", "w") as fh:
    fh.write("category\tn\n"); [fh.write(f"{k}\t{v}\n") for k, v in out.items()]
print(out)
