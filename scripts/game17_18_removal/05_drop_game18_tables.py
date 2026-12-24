#!/usr/bin/env python3
"""Table 6 (Table_P1_convergence) and the S. macrocarpon substitution table without GAME18; totals recomputed
from the remaining rows. Rows are removed, no other cell is changed (the committed GAME4/GAME7 values stand)."""
import re, subprocess, io
ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
BASE = "cb3a0c0"
def base(rel): return subprocess.run(["git", "-C", ROOT, "show", f"{BASE}:{rel}"], capture_output=True, check=True).stdout.decode()
GAME = {"GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11"}; STER = {"SGT1", "SGT2", "SGT3"}
# Table 6
rel = "results/tables/Table_P1_convergence.tsv"; lines = base(rel).splitlines()
hdr = next(l for l in lines if l.startswith("family\t")).split("\t")
body = [l for l in lines if not l.startswith("#") and not l.startswith("family\t") and l.split("\t")[0] != "GAME18"]
mac = {l.split("\t")[0]: int(l.split("\t")[hdr.index("mac_branch_sub")]) for l in body}
aeth = {l.split("\t")[0]: int(l.split("\t")[hdr.index("aeth_branch_sub")]) for l in body}
g, s = sum(v for k, v in mac.items() if k in GAME), sum(v for k, v in mac.items() if k in STER)
out = []
for l in lines:
    if l.split("\t")[0] == "GAME18": continue
    if l.startswith("# GAME18 re-polarised"):
        out.append("# GAME17 and GAME18 removed 2026-12-22: neither has an ortholog in the four genomes (results/game17_18_orthology);"); continue
    if l.startswith("#   3-taxon unpolarised") or l.startswith("#   (110 I>L"): continue
    if l.startswith("#   With GAME4=13 and GAME18=5"):
        out.append(f"#   With GAME4=13 the GAME mac total is {g} (+ {s} sterol-GT = {g + s}); aeth total {sum(aeth.values())}."); continue
    out.append(l)
open(f"{ROOT}/{rel}", "w").write("\n".join(out) + "\n")
print(f"Table 6: GAME mac {g}, sterol {s}, all {g + s}; aeth {sum(aeth.values())}")
# S. macrocarpon substitution table
rel = "results/tables/Table_P1_macrocarpon_substitutions.tsv"
open(f"{ROOT}/{rel}", "w", newline="").write("".join(l for l in base(rel).splitlines(keepends=True) if l.split("\t")[0] != "GAME18"))
