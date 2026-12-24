#!/usr/bin/env python3
"""One row per audited locus: the three tests in short form (for the paper statement) + verdict."""
import csv, re
R = "results/pathway_ortholog_audit"
rows = list(csv.DictReader(open(f"{R}/audit_table.tsv"), delimiter="\t"))
with open(f"{R}/audit_summary.tsv", "w") as fh:
    fh.write("family\tspecies\tlocus\trole\tidentity_pct\treverse_best_hit_is_tomato_gene\tstrict_RBH\ttree_groups_with_tomato_gene_only (SH-aLRT/UFBoot)\tcollinear_with_tomato_gene\tat_syntenic_position\tverdict\n")
    for r in rows:
        sup = re.search(r"\(([^)]*)\)", r["tree_placement"]); sup = sup.group(1) if sup else ""
        tree = ("yes (" + sup + ")") if r["tree_placement"].startswith("yes") else "no (" + r["tree_placement"].split("nearest tomato ")[1].split(";")[0] + ")"
        syn = "yes (block " + r["synteny"].split("block ")[1] + ")" if r["synteny"].startswith("yes") else "no"
        fh.write("\t".join([r["family"], r["species"], r["locus"], r["role"], r["identity_pct"], r["reverse_best_is_anchor"],
                            r["reciprocal_best_hit"].split(" ")[0], tree, syn, r["positional_synteny"], r["verdict"]]) + "\n")
print(open(f"{R}/audit_summary.tsv").read())
