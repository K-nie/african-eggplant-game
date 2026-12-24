#!/usr/bin/env python3
"""Main-text Table 4 (Table5_GAME_tree_congruence) and Table 7 (Table_P1_lead_enzyme_variants) without the GAME18 rows
(GAME18 removed from the pathway set; Table 6 already without it). Rows removed only; read from the pre-removal commit."""
import subprocess
ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
for rel in ("results/tables/Table5_GAME_tree_congruence.tsv", "results/tables/Table_P1_lead_enzyme_variants.tsv"):
    t = subprocess.run(["git", "-C", ROOT, "show", f"cb3a0c0:{rel}"], capture_output=True, check=True).stdout.decode()
    lines = t.splitlines(keepends=True); keep = [l for l in lines if l.split("\t")[0] not in ("GAME17", "GAME18")]
    open(f"{ROOT}/{rel}", "w", newline="").write("".join(keep)); print(rel, len(lines) - len(keep), "rows removed")
