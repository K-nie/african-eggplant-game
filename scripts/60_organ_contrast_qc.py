#!/usr/bin/env python
"""Paper 1 (§3.6 reviewer pass) — per-SNP QC on the 11 organ-contrast candidate loci.

A reviewer asked that the candidate-locus allele-frequency contrast rest on a QC'd SNP
set, not the raw caller output, because a handful of artefactual SNPs (collapsed
paralogs, repeat-inflated depth, low-mapping-quality sites) can manufacture or inflate
a locus F_ST. We apply the QC to ALL 11 loci (not only the re-anchored chr10 GAME4),
since the same artefacts can shift any locus, and report what each filter removes per
locus so the effect is auditable before the statistics are recomputed.

Filters (per SNP, within the 11 locus windows of GAME_candidate_loci.bed):
  ExcHet   one-sided excess-heterozygosity test p (bcftools +fill-tags). Excess het is
           the classic signature of two paralogous loci collapsed onto one reference
           position (every "heterozygote" is a fixed difference between the copies).
           FAIL: ExcHet < 1e-6.  [chr10 GAME4 is a P450-paralog-inflated orthogroup, so
           this is the most load-bearing filter here.]
  HWE      Hardy-Weinberg p (fill-tags), REPORTED not filtered: the panel pools three
           groups (Gilo/Shum/wild), so genome-wide HWE departure is expected from
           structure, not artefact; ExcHet (one-sided) is the artefact-specific test.
  DP       site raw read depth (INFO/DP). FAIL if DP < 0.25*median or DP > 2.0*median
           of the site-DP distribution across all locus SNPs (too-low = unreliable call;
           too-high = repeat/CNV collapse). Thresholds reported with the medians.
  MQ       average mapping quality (INFO/MQ). FAIL: MQ < 40.
  MQ0F     fraction of MQ0 reads (INFO/MQ0F). FAIL: MQ0F > 0.10.
           NOTE: this caller VCF retains average MQ and the MQ0 fraction, NOT the
           per-read MAPQ distribution, so the reviewer's "fraction of reads with
           MAPQ<20" is APPROXIMATED by (MQ<40 OR MQ0F>0.10). Documented substitution.

Output:
  results/tables/Table_P1_organ_qc_per_locus.tsv   per-locus: n SNPs in, removed by each
                                                    filter (ExcHet/DP/MQ/MQ0F), n pass
  results/source_data/organ_qc_per_snp.tsv          per-SNP QC metrics + pass/fail + reason
  results/source_data/organ_qc_fail_positions.tsv   CHROM<TAB>POS of every failed SNP
                                                     (fed to bcftools view -T ^... to build
                                                     the QC-filtered VCF the stats re-run on)
Tool: bcftools 1.x (eggplant-phase1). Stdlib + the bcftools CLI only.
"""
from __future__ import annotations
import subprocess, csv, statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BCF = Path.home() / "miniconda3/envs/eggplant-phase1/bin/bcftools"
VCF = ROOT / "results/cluster_pull/variants/reseq.snps.filtered.vcf.gz"
BED = ROOT / "results/source_data/GAME_candidate_loci.bed"
QC_LOCUS = ROOT / "results/tables/Table_P1_organ_qc_per_locus.tsv"
QC_SNP = ROOT / "results/source_data/organ_qc_per_snp.tsv"
QC_FAIL = ROOT / "results/source_data/organ_qc_fail_positions.tsv"

# thresholds (documented in the module docstring)
EXCHET_MIN = 1e-6
DP_LO_FRAC, DP_HI_FRAC = 0.25, 2.0
# 2026-12-22 (GAME17/GAME18 removed, 9 loci): DP thresholds frozen at the 11-locus values (median 1,091 ->
# [272.75, 2182]) so the SNP set at the nine retained loci is unchanged and matches scripts/62 (DP 273-2182).
# Re-deriving the median from the nine loci (1,039 -> [259.75, 2078]) would flip 31 SNPs at retained loci.
# Set to None to re-derive from the current loci.
DP_FIXED = (272.75, 2182.0)
MQ_MIN = 40.0
MQ0F_MAX = 0.10


def load_loci():
    loci = []
    for ln in BED.read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.split("\t")
        loci.append(dict(chrom=f[0], start=int(f[1]), end=int(f[2]),
                         gene=f[3], gid=f[4]))
    return loci


def region_snps(chrom, start, end):
    """Return list of per-SNP dicts for a locus window, with fill-tags ExcHet/HWE."""
    reg = f"{chrom}:{start}-{end}"
    # subset the region, add ExcHet+HWE over the full 54-sample panel, then query
    p1 = subprocess.Popen([str(BCF), "view", "-r", reg, "-v", "snps", "-m2", "-M2",
                           str(VCF)], stdout=subprocess.PIPE)
    p2 = subprocess.Popen([str(BCF), "+fill-tags", "-", "--", "-t", "ExcHet,HWE,F_MISSING"],
                          stdin=p1.stdout, stdout=subprocess.PIPE)
    p1.stdout.close()
    q = subprocess.Popen([str(BCF), "query", "-f",
                          "%CHROM\t%POS\t%INFO/DP\t%INFO/MQ\t%INFO/MQ0F\t%INFO/ExcHet"
                          "\t%INFO/HWE\t%INFO/F_MISSING\t%INFO/AC\t%INFO/AN\n", "-"],
                         stdin=p2.stdout, stdout=subprocess.PIPE, text=True)
    p2.stdout.close()
    out, _ = q.communicate()
    snps = []
    for ln in out.splitlines():
        c, pos, dp, mq, mq0f, exc, hwe, fmiss, ac, an = ln.split("\t")
        def fnum(x):
            try:
                return float(x)
            except ValueError:
                return None
        snps.append(dict(chrom=c, pos=int(pos), dp=fnum(dp), mq=fnum(mq),
                         mq0f=fnum(mq0f), exchet=fnum(exc), hwe=fnum(hwe),
                         fmiss=fnum(fmiss), ac=fnum(ac), an=fnum(an)))
    return snps


def main():
    loci = load_loci()
    all_snps = []
    for L in loci:
        for s in region_snps(L["chrom"], L["start"], L["end"]):
            s["gene"] = L["gene"]
            all_snps.append(s)

    # DP thresholds from the pooled locus-SNP site-depth distribution
    dps = [s["dp"] for s in all_snps if s["dp"] is not None]
    dp_med = statistics.median(dps) if dps else 0.0
    dp_lo, dp_hi = DP_LO_FRAC * dp_med, DP_HI_FRAC * dp_med
    if DP_FIXED is not None:   # thresholds frozen at the 11-locus values (see DP_FIXED)
        dp_lo, dp_hi = DP_FIXED

    for s in all_snps:
        reasons = []
        if s["exchet"] is not None and s["exchet"] < EXCHET_MIN:
            reasons.append("ExcHet")
        if s["dp"] is not None and (s["dp"] < dp_lo or s["dp"] > dp_hi):
            reasons.append("DP")
        if s["mq"] is not None and s["mq"] < MQ_MIN:
            reasons.append("MQ")
        if s["mq0f"] is not None and s["mq0f"] > MQ0F_MAX:
            reasons.append("MQ0F")
        s["fail"] = reasons
        s["pass"] = len(reasons) == 0

    # per-SNP table
    QC_SNP.parent.mkdir(parents=True, exist_ok=True)
    with QC_SNP.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chrom", "pos", "gene", "DP", "MQ", "MQ0F", "ExcHet", "HWE",
                    "F_MISSING", "AC", "AN", "pass", "fail_reasons"])
        for s in all_snps:
            w.writerow([s["chrom"], s["pos"], s["gene"], s["dp"], s["mq"], s["mq0f"],
                        s["exchet"], s["hwe"], s["fmiss"], s["ac"], s["an"],
                        int(s["pass"]), ",".join(s["fail"])])

    # fail-position list (for bcftools view -T ^...)
    with QC_FAIL.open("w") as fh:
        for s in all_snps:
            if not s["pass"]:
                fh.write(f"{s['chrom']}\t{s['pos']}\n")

    # per-locus report
    with QC_LOCUS.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene", "n_snps", "rm_ExcHet", "rm_DP", "rm_MQ", "rm_MQ0F",
                    "n_fail_any", "n_pass", "pct_removed"])
        for L in loci:
            g = [s for s in all_snps if s["gene"] == L["gene"]]
            n = len(g)
            rm = lambda key: sum(1 for s in g if key in s["fail"])
            nfail = sum(1 for s in g if not s["pass"])
            npass = n - nfail
            pct = 100.0 * nfail / n if n else 0.0
            w.writerow([L["gene"], n, rm("ExcHet"), rm("DP"), rm("MQ"), rm("MQ0F"),
                        nfail, npass, f"{pct:.1f}"])

    print(f"locus-SNP DP median={dp_med:.0f}  keep DP in [{dp_lo:.0f},{dp_hi:.0f}]")
    print(f"total locus SNPs={len(all_snps)}  "
          f"fail={sum(1 for s in all_snps if not s['pass'])}  "
          f"pass={sum(1 for s in all_snps if s['pass'])}")
    print(f"wrote {QC_LOCUS.name}, {QC_SNP.name}, {QC_FAIL.name}")


if __name__ == "__main__":
    main()
