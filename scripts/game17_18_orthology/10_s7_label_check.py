#!/usr/bin/env python3
"""Task 2: compare the members of every S7 subtree with the ortholog list in game_besthit(.tsv, _supp.tsv),
and report subtrees whose S7 label does not match their members. Does not edit S7."""
import csv, re, glob
S7 = "docs/manuscript/PLOS_supporting_datasets/S7_Dataset.tsv"
OUT = "results/game17_18_orthology/task2_s7"
SP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
best = {}
for f in ("results/cluster_pull/game/out/game_besthit.tsv", "results/cluster_pull/game/out/game_besthit_supp.tsv"):
    for r in csv.DictReader(open(f), delimiter="\t"):
        best[r["ref_gene"]] = {s: re.sub(r"\.\d+$", "", r[s]) for s in SP}
rows = [r for r in csv.DictReader((l for l in open(S7) if not l.startswith("#")), delimiter="\t")]
with open(f"{OUT}/s7_members_vs_besthit.tsv", "w") as fh:
    fh.write("subtree\tS7_label\tfamily\tspecies\tsubtree_member\tbesthit_ortholog\tmatch\n")
    summ = []
    for r in rows:
        sub = r["subtree"]; fam = sub.split("_")[0]
        tips = {}
        for l in open(glob.glob(f"results/game_selection/{fam}/subtrees/{sub}/{sub}.tips.txt")[0]):
            s, g = l.strip().split("__"); tips[s] = re.sub(r"\.\d+$", "", g)
        mm = []
        for s in SP:
            m, b = tips.get(s, "-"), best.get(fam, {}).get(s, "-")
            ok = "yes" if m == b else ("absent_in_subtree" if m == "-" else "no")
            fh.write(f"{sub}\t{r['clade']}\t{fam}\t{s}\t{m}\t{b}\t{ok}\n")
            if ok != "yes": mm.append(f"{s}: subtree {m}, besthit {b}")
        summ.append((sub, r["clade"], len(tips), "; ".join(mm) or "all members = besthit orthologs"))
with open(f"{OUT}/s7_label_summary.tsv", "w") as fh:
    fh.write("subtree\tS7_label\tn_tips\tdifferences_from_besthit\n")
    for s in summ: fh.write("\t".join(map(str, s)) + "\n")
