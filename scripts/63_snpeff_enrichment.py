#!/usr/bin/env python
"""Paper 1 (§3.6 reviewer pass) — is the high-divergence set enriched for NON-CODING SNPs?

SnpEff labels a SNP by POSITION (upstream/intron/missense/...), not by regulatory function,
and in a gene-body +/-2 kb window most SNPs are non-coding anyway. So "the differentiated
SNPs are mostly non-coding" is only meaningful as a COMPARISON: is the non-coding fraction
HIGHER among high-delta SNPs than among all QC-passing SNPs at the same locus? This tests
exactly that with a 2x2 Fisher exact test per locus and pooled across loci.

coding   = missense/synonymous/stop/start (coding_nonsyn + coding_syn)
noncoding = UTR, upstream(<=2kb), downstream(<=2kb), intron, splice, other

Input : results/source_data/organ_snpeff_per_snp.tsv  (class + delta, QC-pass SNPs)
Output: results/tables/Table_P1_snpeff_enrichment.tsv  per-locus + pooled 2x2 + Fisher p/OR
"""
import csv, collections
from pathlib import Path
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[1]
SNP = ROOT / "results/source_data/organ_snpeff_per_snp.tsv"
OUT = ROOT / "results/tables/Table_P1_snpeff_enrichment.tsv"
DELTA_FLOOR = 0.35
CODING = {"coding_nonsyn", "coding_syn"}


def main():
    rows = list(csv.DictReader(SNP.open(), delimiter="\t"))
    by = collections.defaultdict(list)
    for r in rows:
        by[r["gene"]].append((float(r["delta"]), r["class"] not in CODING))  # True=noncoding

    out = []
    # pooled accumulators
    P = [[0, 0], [0, 0]]   # [[hiδ_nc, hiδ_cod],[lo_nc, lo_cod]]
    for gene, L in by.items():
        t = [[0, 0], [0, 0]]
        for delta, nc in L:
            hi = 0 if delta >= DELTA_FLOOR else 1
            col = 0 if nc else 1
            t[hi][col] += 1
            P[hi][col] += 1
        nhi = t[0][0] + t[0][1]
        nc_hi = t[0][0]; nc_all = t[0][0] + t[1][0]
        n_all = sum(sum(r) for r in t)
        # Fisher: is noncoding over-represented among high-delta?
        try:
            orr, p = fisher_exact(t, alternative="greater")
        except Exception:
            orr, p = float("nan"), float("nan")
        frac_hi = (nc_hi / nhi) if nhi else float("nan")
        frac_all = (nc_all / n_all) if n_all else float("nan")
        out.append((gene, n_all, nhi, f"{frac_all:.3f}", f"{frac_hi:.3f}",
                    f"{orr:.3f}" if orr == orr else "NA",
                    f"{p:.4f}" if p == p else "NA"))

    orr_p, p_p = fisher_exact(P, alternative="greater")
    nhi_p = P[0][0] + P[0][1]; nall_p = sum(sum(r) for r in P)
    fh_hi = P[0][0] / nhi_p if nhi_p else float("nan")
    fh_all = (P[0][0] + P[1][0]) / nall_p
    out.append(("POOLED", nall_p, nhi_p, f"{fh_all:.3f}", f"{fh_hi:.3f}",
                f"{orr_p:.3f}", f"{p_p:.4f}"))

    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["locus", "n_qc_snps", "n_high_delta", "noncoding_frac_all",
                    "noncoding_frac_highdelta", "fisher_OR", "fisher_p_greater"])
        for r in out:
            w.writerow(r)
    print(f"{'locus':10s} {'nSNP':>5s} {'nHiδ':>5s} {'nc_all':>7s} {'nc_hiδ':>7s} "
          f"{'OR':>7s} {'p':>7s}")
    for r in out:
        print(f"{r[0]:10s} {r[1]:5d} {r[2]:5d} {r[3]:>7s} {r[4]:>7s} {r[5]:>7s} {r[6]:>7s}")


if __name__ == "__main__":
    main()
