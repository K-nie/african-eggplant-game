#!/usr/bin/env python
"""GAME9 12th-locus QC: script 60's per-SNP filters applied to the GAME9 window with the
FIXED thresholds of the original 11-locus run (DP median 1091 -> keep DP in [272.75, 2182];
ExcHet < 1e-6 fail; MQ < 40 fail; MQ0F > 0.10 fail), so the existing 11 loci keep exactly
their filters. Writes the 11-locus fail list + GAME9 failures to results/game9_locus/."""
import importlib.util, csv
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("qc60", ROOT / "scripts/60_organ_contrast_qc.py")
qc = importlib.util.module_from_spec(spec); spec.loader.exec_module(qc)   # reuse region_snps()
DP_LO, DP_HI, EXC, MQ_MIN, MQ0F_MAX = 272.75, 2182.0, 1e-6, 40.0, 0.10
OUT = ROOT / "results/game9_locus"
snps = qc.region_snps("chr1", 93689865, 93695595)
rows, fails = [], []
for s in snps:
    why = []
    if s["exchet"] is not None and s["exchet"] < EXC: why.append("ExcHet")
    if s["dp"] is None or s["dp"] < DP_LO or s["dp"] > DP_HI: why.append("DP")
    if s["mq"] is not None and s["mq"] < MQ_MIN: why.append("MQ")
    if s["mq0f"] is not None and s["mq0f"] > MQ0F_MAX: why.append("MQ0F")
    rows.append({**s, "gene": "GAME9", "pass": not why, "fail_reasons": ",".join(why)})
    if why: fails.append((s["chrom"], s["pos"]))
with open(OUT / "game9_qc_per_snp.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows)
base = (ROOT / "results/source_data/organ_qc_fail_positions.tsv").read_text()
(OUT / "organ_qc_fail_positions_12.tsv").write_text(base + "".join(f"{c}\t{p}\n" for c, p in fails))
from collections import Counter
print(f"GAME9 SNPs in window: {len(rows)}; fail any: {len(fails)}; pass: {len(rows)-len(fails)}")
print("removed by:", Counter(r for x in rows for r in x["fail_reasons"].split(",") if r))
