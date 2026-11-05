#!/usr/bin/env python
"""Frequency-aware site-frequency spectrum (SFS) at NLR vs matched-control genes,
split by nonsynonymous (N) and synonymous (S) sites.

Motivation (reviewer-response, RQ4). The piN/piS load metric (script 33) shows
NLRs carry ~45% higher piN/piS AND ~73% higher synonymous diversity than
length/GC-matched controls. A raised piN/piS is consistent with two very
different processes: (a) a deleterious-load interpretation, where relaxed
purifying selection lets weakly-deleterious nonsynonymous variants drift up as
an EXCESS OF RARE derived alleles; or (b) a balancing/diversifying interpretation,
where long-lived allelic diversity at the recognition surface leaves an EXCESS OF
INTERMEDIATE-FREQUENCY nonsynonymous alleles. The two leave opposite signatures in
the folded SFS. This script measures that signature directly.

Method. Reuse the EXACT NLR complement and matched controls from the load metric
(script 33: compute_gene_load -> match_controls, same reference/GFF/NLR-id list,
same k and seed). Then take a second pass over the panel VCF and bin every coding
SNP that falls in an NLR or a matched control by minor-allele frequency (MAF, so
the spectrum is FOLDED -- we have no outgroup to polarise ancestral/derived), keeping
N and S sites separate. MAF is a proportion (min(ac, n-ac)/n_called) rather than a
raw count, because per-site n_called varies with missing data across the 54-accession
panel. Report the folded SFS (normalised within each class x site-type), the fraction
of nonsynonymous variants that are common (MAF >= 0.20) vs rare (MAF < 0.05) for NLR
vs control, and a chi-square on the N-site MAF-bin shape (NLR vs control). Load predicts
NLR N-sites shifted toward rare; balancing/diversifying predicts NLR N-sites shifted
toward intermediate frequency.

No new external inputs: same CFG as script 33. Writes a TSV + JSON to
results/nlr_load/ and prints the reading.
"""
from __future__ import annotations
import importlib.util
import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2_contingency

# Resolve paths relative to THIS script so the module runs unchanged on the local
# Mac and on the HTCondor cluster (different absolute project roots). script 33 sits
# next to this file; its module name begins with a digit -> import by path.
SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parent
_spec = importlib.util.spec_from_file_location(
    "nlr_load", str(SCRIPT_DIR / "33_nlr_load_metric.py"))
m = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(m)


def resolve_cfg():
    """Input paths: env-var overrides (for the cluster, where the project root and
    the VCF path differ) falling back to script 33's local CFG."""
    c = dict(m.CFG)
    for key, env in (("vcf", "NLR_VCF"), ("ref", "NLR_REF"),
                     ("gff", "NLR_GFF"), ("nlr", "NLR_IDS")):
        v = os.environ.get(env)
        if v:
            c[key] = Path(v)
    return c

# MAF bin edges (folded spectrum). Left-closed, right-open except final bin.
BIN_EDGES = [0.0, 0.05, 0.10, 0.20, 0.30, 0.40, 0.5000001]
BIN_LABELS = ["[0,0.05)", "[0.05,0.10)", "[0.10,0.20)",
              "[0.20,0.30)", "[0.30,0.40)", "[0.40,0.50]"]
RARE_MAX = 0.05      # rare = MAF < 0.05
COMMON_MIN = 0.20    # common/intermediate = MAF >= 0.20


def bin_index(maf):
    for i in range(len(BIN_EDGES) - 1):
        if BIN_EDGES[i] <= maf < BIN_EDGES[i + 1]:
            return i
    return len(BIN_LABELS) - 1


def build_gene_lookup(genes, genome):
    """Reconstruct per-gene CDS + genomic-position->coding-index map and a
    chrom->{pos:gene} lookup, mirroring compute_gene_load's setup exactly."""
    G = {}
    pos_lookup = defaultdict(dict)
    for gene, meta in genes.items():
        cds, pos2idx = m.gene_cds_and_map(meta, genome)
        if len(cds) < 3:
            continue
        G[gene] = dict(cds=cds, pos2idx=pos2idx, strand=meta["strand"])
        for gpos in pos2idx:
            pos_lookup[meta["chrom"]][gpos] = gene
    return G, pos_lookup


def main():
    cfg = resolve_cfg()
    for key in ("vcf", "ref", "gff", "nlr"):
        if not Path(cfg[key]).exists():
            raise SystemExit(f"MISSING input [{key}]: {cfg[key]}")
    print("[cfg] " + " | ".join(f"{k}={cfg[k]}" for k in ("vcf", "ref", "gff", "nlr")))

    print("[load] reading reference / GFF / NLR ids ...")
    genome = m.read_fasta(cfg["ref"])
    genes = m.parse_gff_genes(cfg["gff"])
    nlr_ids = set(l.strip() for l in open(cfg["nlr"]) if l.strip())

    print("[load] first VCF pass: per-gene load + control matching ...")
    load = m.compute_gene_load(genes, genome, cfg["vcf"])
    matches = m.match_controls(load, nlr_ids, k=5, seed=0)

    nlr_in_load = set(g for g in nlr_ids if g in load)
    ctrl_all = set(c for cs in matches.values() for c in cs)
    print(f"       NLR in load: {len(nlr_in_load)} | matched controls: {len(ctrl_all)}")

    # class per gene for the SFS pass
    gene_class = {}
    for g in nlr_in_load:
        gene_class[g] = "NLR"
    for g in ctrl_all:
        gene_class[g] = "control"

    print("[sfs]  building gene lookup ...")
    G, pos_lookup = build_gene_lookup(genes, genome)

    # counts[class][site_type] = np.array over MAF bins
    counts = {c: {"N": np.zeros(len(BIN_LABELS)), "S": np.zeros(len(BIN_LABELS))}
              for c in ("NLR", "control")}

    print("[sfs]  second VCF pass: MAF binning at N/S sites ...")
    n_seen = 0
    for chrom, pos, ref, alt, ac, nc in m.parse_vcf_sites(cfg["vcf"]):
        gene = pos_lookup.get(chrom, {}).get(pos)
        if gene is None:
            continue
        cls = gene_class.get(gene)
        if cls is None:
            continue
        if nc < 2 or ac == 0 or ac == nc:
            continue  # monomorphic within called set
        g = G[gene]
        idx = g["pos2idx"][pos]
        rb, ab = (ref, alt) if g["strand"] == "+" else (m.revcomp(ref), m.revcomp(alt))
        site = m.classify_snp(g["cds"], idx, rb, ab)
        if site is None:
            continue
        maf = min(ac, nc - ac) / nc
        counts[cls][site][bin_index(maf)] += 1
        n_seen += 1
    print(f"       binned {n_seen} coding SNPs at NLR/control genes")

    # ---- summaries ----
    def frac(vec, lo, hi):
        tot = vec.sum()
        if tot == 0:
            return float("nan")
        mask = np.zeros(len(BIN_LABELS), bool)
        for i in range(len(BIN_LABELS)):
            l, r = BIN_EDGES[i], BIN_EDGES[i + 1]
            # bin i is "common" if its left edge >= COMMON_MIN; "rare" if right edge <= RARE_MAX
            if lo is not None and l < lo:
                continue
            if hi is not None and r > hi + 1e-9:
                continue
            mask[i] = True
        return vec[mask].sum() / tot

    rows = []
    summary = {"bin_labels": BIN_LABELS,
               "n_nlr_genes": len(nlr_in_load), "n_control_genes": len(ctrl_all),
               "n_coding_snps_binned": n_seen}
    for cls in ("NLR", "control"):
        for st in ("N", "S"):
            vec = counts[cls][st]
            tot = vec.sum()
            norm = (vec / tot).tolist() if tot else [float("nan")] * len(vec)
            rows.append([cls, st, int(tot)] + vec.astype(int).tolist())
            summary[f"{cls}_{st}_counts"] = vec.astype(int).tolist()
            summary[f"{cls}_{st}_norm"] = norm

    # fraction of N variants rare / common, NLR vs control
    for cls in ("NLR", "control"):
        summary[f"{cls}_N_frac_rare"] = frac(counts[cls]["N"], None, RARE_MAX)
        summary[f"{cls}_N_frac_common"] = frac(counts[cls]["N"], COMMON_MIN, None)
        summary[f"{cls}_S_frac_rare"] = frac(counts[cls]["S"], None, RARE_MAX)
        summary[f"{cls}_S_frac_common"] = frac(counts[cls]["S"], COMMON_MIN, None)

    # chi-square: N-site MAF-bin shape, NLR vs control
    tblN = np.vstack([counts["NLR"]["N"], counts["control"]["N"]])
    keepN = tblN.sum(0) > 0
    chi2N, pN, dofN, _ = chi2_contingency(tblN[:, keepN])
    tblS = np.vstack([counts["NLR"]["S"], counts["control"]["S"]])
    keepS = tblS.sum(0) > 0
    chi2S, pS, dofS, _ = chi2_contingency(tblS[:, keepS])
    summary.update(chi2_N=chi2N, p_N=pN, dof_N=int(dofN),
                   chi2_S=chi2S, p_S=pS, dof_S=int(dofS))

    # 2x2: N-site rare vs common, NLR vs control
    def rare_common(cls, st):
        v = counts[cls][st]
        rare = sum(v[i] for i in range(len(BIN_LABELS)) if BIN_EDGES[i + 1] <= RARE_MAX + 1e-9)
        common = sum(v[i] for i in range(len(BIN_LABELS)) if BIN_EDGES[i] >= COMMON_MIN)
        return rare, common
    nr, nc_ = rare_common("NLR", "N")
    cr, cc = rare_common("control", "N")
    tab2 = np.array([[nr, nc_], [cr, cc]])
    chi2_2, p2, dof2, _ = chi2_contingency(tab2)
    summary.update(N_rare_common_NLR=[nr, nc_], N_rare_common_control=[cr, cc],
                   chi2_N_2x2=chi2_2, p_N_2x2=p2)

    # ---- persist ----
    outdir = Path(os.environ.get("NLR_OUTDIR", ROOT / "results/nlr_load"))
    outdir.mkdir(parents=True, exist_ok=True)
    tsv = outdir / "nlr_sfs_bins.tsv"
    with open(tsv, "w") as fh:
        fh.write("\t".join(["class", "site_type", "total"] + BIN_LABELS) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(outdir / "nlr_sfs_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    # ---- reading ----
    print("\n===== folded SFS: NLR vs matched control =====")
    print(f"{'class':8} {'site':4} {'total':>7}  " + "  ".join(f"{b:>12}" for b in BIN_LABELS))
    for cls in ("NLR", "control"):
        for st in ("N", "S"):
            vec = counts[cls][st]
            tot = vec.sum()
            nrm = vec / tot if tot else vec
            print(f"{cls:8} {st:4} {int(tot):>7}  " +
                  "  ".join(f"{x:>12.3f}" for x in nrm))
    print(f"\nN-site rare (MAF<0.05):   NLR {summary['NLR_N_frac_rare']:.3f}   "
          f"control {summary['control_N_frac_rare']:.3f}")
    print(f"N-site common (MAF>=0.20): NLR {summary['NLR_N_frac_common']:.3f}   "
          f"control {summary['control_N_frac_common']:.3f}")
    print(f"S-site common (MAF>=0.20): NLR {summary['NLR_S_frac_common']:.3f}   "
          f"control {summary['control_S_frac_common']:.3f}")
    print(f"\nchi-square N-site SFS shape (NLR vs control): "
          f"chi2={chi2N:.2f}, dof={dofN}, p={pN:.3g}")
    print(f"chi-square 2x2 N rare-vs-common:               "
          f"chi2={chi2_2:.2f}, p={p2:.3g}   "
          f"[NLR rare/common {nr:.0f}/{nc_:.0f}; control {cr:.0f}/{cc:.0f}]")
    print(f"\n[write] {tsv}")
    print(f"[write] {outdir / 'nlr_sfs_summary.json'}")


if __name__ == "__main__":
    main()
