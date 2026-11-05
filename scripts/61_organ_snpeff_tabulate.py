#!/usr/bin/env python
"""Paper 1 (§3.6 reviewer pass) — SnpEff effect class x high-divergence tabulation.

Annotates the QC-passed organ-contrast locus SNPs (scripts 60 QC + 40 per-SNP delta/F_ST)
with SnpEff (custom Solaet3 build) and asks, per locus, WHICH functional class the most
organ-differentiated SNPs fall in — coding (missense/synonymous/stop) versus non-coding
(5'/3' UTR, intron, splice-region). This is the evidence that distinguishes a coding from
a regulatory-associated basis for any surviving organ-frequency divergence: if the high-delta
/ high-F_ST SNPs at a locus are UTR/intron rather than missense, the divergence is
regulatory-annotated, not amino-acid-changing.

Inputs:
  <scratch>/loci.qcpass.ann.vcf                 SnpEff-annotated QC-pass locus SNPs (ANN field)
  results/source_data/organ_contrast_per_snp.tsv  per-SNP gene/delta/F_ST (QC-passed, script 40)
Outputs:
  results/tables/Table_P1_organ_snpeff_perlocus.tsv   per-locus effect-class counts, overall
                                                       and among high-delta (>=0.35) and
                                                       high-F_ST (>=0.15) SNPs
  results/source_data/organ_snpeff_per_snp.tsv         per-SNP effect+impact+delta+F_ST
Thresholds mirror the pre-registered detection floor: delta>=0.35, F_ST>=0.15.
SnpEff 4.3t, custom Solaet3 GFF3 DB. Stdlib only.
"""
import csv, collections, os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SC = Path(os.environ["SC"]) if "SC" in os.environ else Path(
    "/private/tmp/claude-501/-Users-black-einstein-Desktop-Other-Projects-"
    "AFRICAN-EGGPLANT/a334bdc4-187c-4173-820a-b8a8f92c1526/scratchpad")
ANN_VCF = SC / "loci.qcpass.ann.vcf"
PERSNP = ROOT / "results/source_data/organ_contrast_per_snp.tsv"
OUT_LOCUS = ROOT / "results/tables/Table_P1_organ_snpeff_perlocus.tsv"
OUT_SNP = ROOT / "results/source_data/organ_snpeff_per_snp.tsv"

DELTA_FLOOR, FST_FLOOR = 0.35, 0.15

# coarse functional class from the SnpEff effect term (primary annotation)
def classify(effect):
    e = effect.lower()
    if "missense" in e or "stop_gained" in e or "stop_lost" in e or "start_lost" in e:
        return "coding_nonsyn"
    if "synonymous" in e or "stop_retained" in e:
        return "coding_syn"
    if "splice" in e:
        return "splice"
    if "utr" in e:
        return "UTR"
    if "upstream" in e:
        return "upstream_2kb"
    if "downstream" in e:
        return "downstream_2kb"
    if "intron" in e:
        return "intron"
    return "other_noncoding"


def primary_ann(info):
    for field in info.split(";"):
        if field.startswith("ANN="):
            first = field[4:].split(",")[0].split("|")
            # ANN = Allele|Annotation|Impact|Gene|...
            return first[1], first[2]   # effect, impact
    return "none", "NONE"


def main():
    # per-SNP delta/F_ST keyed by (chrom,pos)
    stat = {}
    with PERSNP.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            stat[(r["chrom"], int(r["pos"]))] = (r["gene"], float(r["delta"]),
                                                 float(r["fst_gilo_shum"]))

    rows = []
    for ln in ANN_VCF.read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        chrom, pos, info = f[0], int(f[1]), f[7]
        eff, impact = primary_ann(info)
        cls = classify(eff)
        g, delta, fst = stat.get((chrom, pos), ("NA", float("nan"), float("nan")))
        rows.append(dict(chrom=chrom, pos=pos, gene=g, effect=eff, impact=impact,
                         cls=cls, delta=delta, fst=fst))

    with OUT_SNP.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chrom", "pos", "gene", "effect", "impact", "class", "delta", "fst"])
        for r in rows:
            w.writerow([r["chrom"], r["pos"], r["gene"], r["effect"], r["impact"],
                        r["cls"], f"{r['delta']:.4f}", f"{r['fst']:.4f}"])

    CLASSES = ["coding_nonsyn", "coding_syn", "splice", "UTR", "upstream_2kb",
               "downstream_2kb", "intron", "other_noncoding"]
    genes = []
    seen = set()
    for r in rows:
        if r["gene"] not in seen and r["gene"] != "NA":
            seen.add(r["gene"]); genes.append(r["gene"])

    with OUT_LOCUS.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene", "subset", "n"] + CLASSES)
        for g in genes:
            gr = [r for r in rows if r["gene"] == g]
            for subset, sel in [("all", gr),
                                ("high_delta", [r for r in gr if r["delta"] >= DELTA_FLOOR]),
                                ("high_fst", [r for r in gr if r["fst"] >= FST_FLOOR])]:
                c = collections.Counter(r["cls"] for r in sel)
                w.writerow([g, subset, len(sel)] + [c.get(k, 0) for k in CLASSES])

    # console summary: among high-delta SNPs, coding-nonsyn vs regulatory/noncoding
    print(f"{'gene':7s} {'nHiDel':>6s} {'nonsyn':>6s} {'syn':>3s} {'UTR':>3s} "
          f"{'up2k':>4s} {'down':>4s} {'intron':>6s} {'splice':>6s} {'other':>5s}")
    for g in genes:
        hi = [r for r in rows if r["gene"] == g and r["delta"] >= DELTA_FLOOR]
        c = collections.Counter(r["cls"] for r in hi)
        print(f"{g:7s} {len(hi):6d} {c.get('coding_nonsyn',0):6d} "
              f"{c.get('coding_syn',0):3d} {c.get('UTR',0):3d} "
              f"{c.get('upstream_2kb',0):4d} {c.get('downstream_2kb',0):4d} "
              f"{c.get('intron',0):6d} {c.get('splice',0):6d} "
              f"{c.get('other_noncoding',0):5d}")
    print(f"\nwrote {OUT_LOCUS.name}, {OUT_SNP.name}")


if __name__ == "__main__":
    main()
