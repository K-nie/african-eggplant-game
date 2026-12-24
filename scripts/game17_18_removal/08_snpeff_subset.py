#!/usr/bin/env python3
"""SnpEff tables for the 9-locus set. The custom Solaet3 SnpEff 4.3t database and the annotated VCF of the original
run (scripts/61) no longer exist. SnpEff annotates each SNP independently of the locus set, so the 9-locus tables are
the committed ones minus the GAME17 and GAME18 rows, PROVIDED the QC-passed per-SNP set at the nine loci is unchanged.
This script asserts that (organ_contrast_per_snp.tsv, rerun by scripts/40, vs the committed file) and then filters."""
import subprocess, sys
ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
BASE = "cb3a0c0"; DROP = {"GAME17", "GAME18"}
def base(rel): return subprocess.run(["git", "-C", ROOT, "show", f"{BASE}:{rel}"], capture_output=True, check=True).stdout.decode()
old = [l for l in base("results/source_data/organ_contrast_per_snp.tsv").splitlines(keepends=True)]
new = open(f"{ROOT}/results/source_data/organ_contrast_per_snp.tsv").read().splitlines(keepends=True)
hdr = old[0].rstrip("\n").split("\t"); gi = hdr.index("gene")
old9 = [old[0]] + [l for l in old[1:] if l.split("\t")[gi] not in DROP]
if old9 != new:
    sys.exit(f"per-SNP set changed: {len(old9)} vs {len(new)} lines -- filtering the SnpEff tables would be invalid")
print(f"per-SNP table identical to the committed one minus GAME17/GAME18 ({len(new) - 1} SNPs)")
for rel in ("results/source_data/organ_snpeff_per_snp.tsv", "results/tables/Table_P1_organ_snpeff_perlocus.tsv"):
    lines = base(rel).splitlines(keepends=True); h = lines[0].rstrip("\n").split("\t"); k = h.index("gene")
    keep = [lines[0]] + [l for l in lines[1:] if l.split("\t")[k] not in DROP]
    open(f"{ROOT}/{rel}", "w", newline="").write("".join(keep)); print(rel, len(lines) - 1, "->", len(keep) - 1, "rows")
