#!/usr/bin/env python3
"""Reconcile the two orthogroup counts of the OrthoFinder 3.1.2 run (Results_Aug19), 2026-12-08.

Table 2 copies OrthoFinder's Statistics_Overall.tsv, which counts root-level phylogenetic hierarchical orthogroups
(N0 HOGs, WorkingDirectory/N0.ids.tsv): 34,348 orthogroups, 24,207 with all four species, 18,942 single-copy.
Fig. S7 (results/source_data/Fig2a_orthogroup_partition.csv) and the single-copy supermatrix use the MCL orthogroups
(Orthogroups/Orthogroups.GeneCount.tsv): 34,335, 24,206 and 18,941. Both sets hold the same 146,633 genes.
Each N0 HOG records its parent MCL orthogroup; the difference is 13 MCL orthogroups that the gene-tree step splits
into two root HOGs each. Writes results/tables/Table_orthogroup_MCL_vs_HOG.tsv (the 13 splits) and prints the
four-class partition under each definition."""
import csv, collections, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
R = ROOT / "data/orthofinder_out/Results_Aug19"
gc = {r[0]: list(map(int, r[1:5])) for r in list(csv.reader(open(R / "Orthogroups/Orthogroups.GeneCount.tsv"), delimiter="\t"))[1:]}
hog = list(csv.reader(open(R / "WorkingDirectory/N0.ids.tsv"), delimiter="\t"))[1:]
def comp(r):
    ids = [g for c in r[3:7] for g in c.split(", ") if g.strip()]
    return [sum(1 for g in ids if g.startswith(f"{i}_")) for i in range(4)]
H = [(r[0].replace("N0.ids.", ""), r[1], comp(r)) for r in hog]
def partition(counts):
    p = collections.Counter()
    for c in counts:
        k = sum(x > 0 for x in c)
        p["single-copy core (1:1:1:1)" if c == [1, 1, 1, 1] else "multi-copy core (all 4)" if k == 4 else
          "shared (2-3 genomes)" if k in (2, 3) else "species-specific (1 genome)"] += 1
    return p
order = ["single-copy core (1:1:1:1)", "multi-copy core (all 4)", "shared (2-3 genomes)", "species-specific (1 genome)"]
pm, ph = partition(gc.values()), partition(c for _, _, c in H)
print("class\tMCL orthogroups (Fig. S7, supermatrix)\troot HOGs (Table 2 / Statistics_Overall)")
for k in order: print(f"{k}\t{pm[k]}\t{ph[k]}")
print(f"total\t{sum(pm.values())}\t{sum(ph.values())}")
byog = collections.defaultdict(list)
for h, o, c in H: byog[o].append((h, c))
split = {o: v for o, v in byog.items() if len(v) > 1}
cls = lambda c: ("single-copy core" if c == [1, 1, 1, 1] else f"{sum(x > 0 for x in c)} species")
with open(ROOT / "results/tables/Table_orthogroup_MCL_vs_HOG.tsv", "w") as fh:
    fh.write("# MCL orthogroups split into two root HOGs by OrthoFinder 3.1.2 (Results_Aug19). Counts: aethiopicum, anguivi, macrocarpon, torvum.\n")
    fh.write("MCL_orthogroup\tMCL_counts\tMCL_class\tHOG\tHOG_counts\tHOG_class\n")
    for o, v in sorted(split.items()):
        for h, c in v:
            fh.write(f"{o}\t{gc[o]}\t{cls(gc[o])}\t{h}\t{c}\t{cls(c)}\n")
print(f"{len(split)} MCL orthogroups split into {sum(len(v) for v in split.values())} HOGs")
