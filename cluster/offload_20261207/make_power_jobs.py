#!/usr/bin/env python3
"""Write power_jobs.txt for power.sub (HyPhy SimulateMG94 design): one line per family x cell x 5-replicate batch.
Cells: null (omega_bg on every branch) + target branch (aethiopicum, macrocarpon) at 2x, 5x, 10x omega_bg; a target
branch whose fitted length is 0 is skipped (identical to the null by construction). 20 replicates per cell."""
import json, pathlib
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]
P = json.load(open(ROOT / "results/power_analysis/family_params.json"))
NREP, BATCH = 20, 5
rows = []; skipped = []
for f, p in P.items():
    cells = [("none", 1)]
    for fg in ("aethiopicum", "macrocarpon"):
        if p["branch_lengths"].get(fg, 0) > 0: cells += [(fg, m) for m in (2, 5, 10)]
        else: skipped.append(f"{f}/{fg}")
    for fg, m in cells:
        rows += [f"{f} {fg} {m} {r0} {r0 + BATCH}" for r0 in range(0, NREP, BATCH)]
(HERE / "power_jobs.txt").write_text("\n".join(rows) + "\n")
print(f"{len(rows)} jobs, {len(rows) * BATCH} replicates; zero-length target branches skipped: {', '.join(skipped)}")
