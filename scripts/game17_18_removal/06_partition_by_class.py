#!/usr/bin/env python3
"""Organ-partition null by enzyme class (scripts/73 recompute_partition and recompute_macsub, unchanged logic and seed
20261103) for the 9-locus set: GAME units = chr7 cluster (GAME1/2/6/11), GAME7, GAME4_chr10; sterol GTs separate.
Full panel and the 40-accession panel. `--reproduce` runs the old 5-unit GAME set on the committed inputs as a check."""
import sys, subprocess, importlib.util, tempfile, numpy as np
from pathlib import Path
ROOT = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip())
spec = importlib.util.spec_from_file_location("m73", ROOT / "scripts/73_recompute_by_class.py"); m73 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m73)
def run(units_tsv, pool_tsv, out_tsv, game_units):
    m73.PNULL_UNITS, m73.POOL, m73.O_PN = Path(units_tsv), Path(pool_tsv), Path(out_tsv)
    m73.GAME_UNITS = sorted(game_units)  # sorted: scripts/73 iterated a set, so its draw order (and P) depended on the string hash seed
    m73.RNG = np.random.RandomState(20261103)
    return m73.recompute_partition()
if "--reproduce" in sys.argv:
    tmp = Path(tempfile.mkdtemp())
    for rel in ("results/tables/Table_P1_partition_null.tsv", "results/source_data/_partition_bg_pool.tsv"):
        (tmp / Path(rel).name).write_bytes(subprocess.run(["git", "-C", ROOT, "show", f"cb3a0c0:{rel}"], capture_output=True, check=True).stdout)
    r = run(tmp / "Table_P1_partition_null.tsv", tmp / "_partition_bg_pool.tsv", tmp / "out.tsv",
            {"chr7_cluster_GAME1_2_6_11", "GAME7", "GAME17", "GAME4_chr10", "GAME18"})
    print("reproduce (committed 0.3050):", f"{r['emp_p']:.4f}", r["game_units"], r["obs_clean"]); sys.exit()
GU = {"chr7_cluster_GAME1_2_6_11", "GAME7", "GAME4_chr10"}
r = run(ROOT / "results/tables/Table_P1_partition_null.tsv", ROOT / "results/source_data/_partition_bg_pool.tsv",
        ROOT / "results/tables/Table_P1_partition_null_by_class.tsv", GU)
print("full panel:", r["game_units"], "units, clean", r["obs_clean"], f"P {r['emp_p']:.4f}")
L = ROOT / "results/game_selection/label_sensitivity_40acc"
r = run(L / "Table_partition_null_40.tsv", L / "_partition_bg_pool_40.tsv", L / "Table_partition_null_by_class_40.tsv", GU)
print("40 acc:", r["game_units"], "units, clean", r["obs_clean"], f"P {r['emp_p']:.4f}")
# S. macrocarpon substitutions by class (GAME18 row already removed from the input table)
m73.MACSUB = ROOT / "results/tables/Table_P1_macrocarpon_substitutions.tsv"; m73.O_MS = ROOT / "results/tables/Table_P1_macrocarpon_substitutions_by_class.tsv"
m73.GAME = {"GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11"}
print("mac by class:", m73.recompute_macsub()[:2])
