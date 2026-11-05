#!/usr/bin/env python
"""Paper 1 (Option B) — add an `enzyme_class` column (GAME vs UGT80 sterol GT) to the data tables.

SGT1/2/3 are UGT80 sterol 3-beta-glucosyltransferases, kept but marked as a separate class from the
eight GAME genes. Inserts `enzyme_class` immediately after the gene/family id column in each target
file (both the submission copy under upload_v2 and the results/tables source, where present).
Leading comment lines (#) are preserved. Idempotent: skips a file that already has the column.

  GAME      = GAME1, GAME2, GAME4, GAME6, GAME7, GAME11, GAME17, GAME18
  sterol_GT = SGT1, SGT2, SGT3
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GAME = {"GAME1","GAME2","GAME4","GAME6","GAME7","GAME11","GAME17","GAME18"}
STEROL = {"SGT1","SGT2","SGT3"}

def classify(name):
    base = name.split("_")[0].strip()
    if base in GAME: return "GAME"
    if base in STEROL: return "sterol_GT(UGT80)"
    return "NA"

TARGETS = [
    "docs/manuscript/upload_v2/tables/Table3_GAME_inventory.tsv",
    "docs/manuscript/upload_v2/tables/Table5_organ_contrast.tsv",
    "docs/manuscript/upload_v2/tables/Table6_branch_substitutions.tsv",
    "docs/manuscript/upload_v2/supplementary_data/SupplementaryData_P1S5_organ_contrast_per_snp.tsv",
    "docs/manuscript/upload_v2/supplementary_data/SupplementaryData_P1S6_selection_perfamily.tsv",
    "results/tables/Table3_GAME_inventory.tsv",
    "results/tables/Table5_GAME_tree_congruence.tsv",  # has gene col; classify what maps
    "results/tables/Table_P1_organ_contrast.tsv",
    "results/tables/Table_P1_macrocarpon_substitutions.tsv",
]

def process(path):
    p = ROOT / path
    if not p.exists():
        print(f"  skip (absent): {path}"); return
    lines = p.read_text().splitlines()
    comments, body = [], []
    for ln in lines:
        (comments if ln.startswith("#") else body).append(ln)
    if not body:
        print(f"  skip (no body): {path}"); return
    rows = list(csv.reader(body, delimiter="\t"))
    header = rows[0]
    if "enzyme_class" in header:
        print(f"  already has enzyme_class: {path}"); return
    # id column: first of gene/family
    idc = None
    for cand in ("gene", "family", "gene_id"):
        if cand in header:
            idc = header.index(cand); break
    if idc is None:
        print(f"  skip (no gene/family col): {path}"); return
    ins = idc + 1
    newhdr = header[:ins] + ["enzyme_class"] + header[ins:]
    out = [newhdr]
    for r in rows[1:]:
        if not r:
            out.append(r); continue
        name = r[idc] if idc < len(r) else ""
        out.append(r[:ins] + [classify(name)] + r[ins:])
    with p.open("w", newline="") as fh:
        for c in comments:
            fh.write(c + "\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerows(out)
    n_game = sum(1 for r in out[1:] if r and len(r)>ins and r[ins]=="GAME")
    n_ster = sum(1 for r in out[1:] if r and len(r)>ins and r[ins].startswith("sterol"))
    print(f"  + enzyme_class after '{header[idc]}': {path}  (GAME={n_game}, sterol={n_ster})")

if __name__ == "__main__":
    for t in TARGETS:
        process(t)
