#!/usr/bin/env python3
"""xlsx copies of Table 3 and Table 4 (Table5_GAME_tree_congruence) edited in place (formatting kept) to match the tsv:
Table 3 GAME17/GAME18 rows -> no ortholog (counts 0, OG none, corrected tomato IDs, interpretation from the tsv);
Table 4 GAME18 row deleted."""
import csv, openpyxl
T = "results/tables"
tsv = {r["gene"]: r for r in csv.DictReader(open(f"{T}/Table3_GAME_inventory.tsv"), delimiter="\t")}
wb = openpyxl.load_workbook(f"{T}/Table3_GAME_inventory.xlsx"); ws = wb.active
hdr = [c.value for c in ws[1]]
for row in ws.iter_rows(min_row=2):
    g = row[0].value
    if g in ("GAME17", "GAME18"):
        for c, h in zip(row, hdr):
            if h in tsv[g]: c.value = int(tsv[g][h]) if tsv[g][h].isdigit() else tsv[g][h]
wb.save(f"{T}/Table3_GAME_inventory.xlsx")
wb = openpyxl.load_workbook(f"{T}/Table5_GAME_tree_congruence.xlsx"); ws = wb.active
for i in range(ws.max_row, 1, -1):
    if ws.cell(i, 1).value in ("GAME17", "GAME18"): ws.delete_rows(i)
wb.save(f"{T}/Table5_GAME_tree_congruence.xlsx")
print("done")
# 2026-12-23: GAME2 / GAME6 copy numbers corrected in the tsv by scripts/game17_18_removal/22_extra_copies.py are
# carried into the xlsx the same way (rerun this script after 22).
wb = openpyxl.load_workbook(f"{T}/Table3_GAME_inventory.xlsx"); ws = wb.active; hdr = [c.value for c in ws[1]]
for row in ws.iter_rows(min_row=2):
    g = row[0].value
    if g in ("GAME2", "GAME6", "GAME7"):
        for c, h in zip(row, hdr):
            if h in tsv[g]: c.value = int(tsv[g][h]) if tsv[g][h].isdigit() else tsv[g][h]
wb.save(f"{T}/Table3_GAME_inventory.xlsx")
