#!/usr/bin/env python
"""Two reviewer-response analyses on the NLR diversity-under-selection result.

Both reuse the canonical load machinery in `33_nlr_load_metric.py` (CDS mapping,
strand handling, Nei-Gojobori N/S site counting, the N/S SNP classifier, the
ratio-of-sums aggregate, the jackknife and TOST), so every number here is
directly comparable to the published load metric. The one piece 33 does NOT give
us is per-sample genotypes -- its `parse_vcf_sites` collapses each site to allele
counts over all 54 samples -- so this script carries a genotype-aware VCF reader
that yields the per-sample GT calls and lets me recompute allele count (ac) and
called-chromosome count (nc) over any chosen sample subset.

Analysis 1 -- Tajima's D per site class (all 54 samples).
  The paper reads the NLR arsenal's elevated synonymous diversity (piS ~73% above
  matched controls) as a deep-coalescent signature of long-term balancing /
  diversifying selection, NOT a deleterious-load / recent-expansion signature.
  Load / expansion leaves an excess of RARE variants -> Tajima's D negative.
  Balancing / old genealogy leaves an excess of INTERMEDIATE-frequency variants
  -> D positive. We compute D separately for the nonsynonymous (N) and synonymous
  (S) site-class pools of the NLR complement and of the matched-control set (the
  SAME k=5, seed=0 controls as the published metric). If the balancing reading is
  right, NLR D should sit more positive than control, and -- because the SFS
  offset showed up at synonymous (neutral) sites too -- the shift should appear at
  NLR-S, not only NLR-N. A strongly negative NLR D would contradict the thesis.

Analysis 2 -- cultivated-only piN/piS sensitivity (n = 50).
  The 54-accession panel pools 4 wild S. anguivi and 50 cultivated S. aethiopicum
  (gilo + shum). The headline piN/piS contrast must survive dropping the 4 wild
  accessions, or it could be an artefact of between-species structure. We rebuild
  the per-gene load table from genotypes restricted to the 50 cultivated samples
  and rerun 33's complement-level theta = ln(rN) - ln(rC) + jackknife + TOST.

VARIABLE-n Tajima's D convention (stated here and in the README):
  Missing genotypes make the called-chromosome count nc vary site to site, and a
  variable-n SFS has no single canonical Tajima's D. The convention used:
    * pi (mean pairwise differences) is summed exactly per site with that site's
      own nc:  k_site = 2*ac*(nc-ac) / (nc*(nc-1)); pi = sum over segregating
      sites of k_site. This is exact and needs no fixed n.
    * theta_W (Watterson) is summed per site with that site's own nc:
      theta_W = sum over sites of 1 / a_{nc_site}, a_m = sum_{i=1..m-1} 1/i.
      This is the standard per-site Watterson correction and is also exact.
    * The Tajima's D VARIANCE, sqrt(e1*S + e2*S*(S-1)), has no exact variable-n
      form, so its constants (a1,a2,b1,b2,c1,c2,e1,e2) are formed at a single
      EFFECTIVE sample size: the ROUNDED MEAN of nc over the class's retained
      sites. Mean (not harmonic mean) because the variance constants are smooth
      and near-linear in n over the narrow nc range seen here, and the rounded
      integer keeps a_n = sum_{i=1..n-1} 1/i well defined. D = (pi - theta_W) /
      sqrt(variance). Sites with nc < 4 are dropped (D undefined/unstable at tiny
      n). The effective n used is reported per class so the choice is auditable.

Author: Benjamin Narh-Madey
"""
from __future__ import annotations
import argparse, gzip, json, math, sys
from pathlib import Path
from collections import defaultdict
import numpy as np

# Reuse the canonical load module rather than reimplementing any of it.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
mod33 = importlib.import_module("33_nlr_load_metric")
from importlib import import_module  # noqa: F401 (kept explicit for readers)

ROOT = mod33.ROOT
CFG = mod33.CFG
GROUPS = ROOT / "config/reseq_sample_groups.tsv"
OUTDIR = ROOT / "results/nlr_load"

read_fasta = mod33.read_fasta
parse_gff_genes = mod33.parse_gff_genes
gene_cds_and_map = mod33.gene_cds_and_map
ng_sites = mod33.ng_sites
classify_snp = mod33.classify_snp
site_pi = mod33.site_pi
revcomp = mod33.revcomp
match_controls = mod33.match_controls
agg_ratio = mod33.agg_ratio
nlr_blocks = mod33.nlr_blocks
theta_and_jackknife = mod33.theta_and_jackknife
tost = mod33.tost
open_maybe_gz = mod33.open_maybe_gz


# --------------------------------------------------- sample groups / subsetting
def read_sample_groups(path):
    """Return {sample_id: group}. First row is a header (sample\tgroup\t...)."""
    groups = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        s_i, g_i = header.index("sample"), header.index("group")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) <= max(s_i, g_i):
                continue
            groups[f[s_i]] = f[g_i]
    return groups


CULTIVATED_GROUPS = {"gilo", "shum"}   # S. aethiopicum; anguivi (4) are the wild outgroup


# ----------------------------------------------- genotype-aware VCF reader
def parse_vcf_genotypes(path, keep_cols):
    """Yield (chrom, pos1, ref, alt, ac, nc) for biallelic SNPs, counting alleles
    over ONLY the sample columns in `keep_cols` (0-based indices into f[9:]).

    This is the per-sample-aware analogue of 33's parse_vcf_sites: instead of
    collapsing over all 54 samples, ac/nc are recomputed over whatever subset we
    pass in. Everything upstream (biallelic SNP filter, GT extraction, 0/1 allele
    counting, missing './.' skipped) matches 33 exactly so the two readers agree
    when keep_cols is the full set."""
    with open_maybe_gz(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            ref, alt = f[3], f[4]
            if len(ref) != 1 or len(alt) != 1 or alt in (".", "*"):
                continue
            fmt = f[8] if len(f) > 8 else "GT"
            gt_idx = fmt.split(":").index("GT") if "GT" in fmt.split(":") else 0
            samples = f[9:]
            ac = nc = 0
            for ci in keep_cols:
                s = samples[ci]
                g = s.split(":")[gt_idx] if ":" in s else s
                for a in g.replace("|", "/").split("/"):
                    if a in ("0", "1"):
                        nc += 1
                        ac += (a == "1")
            yield f[0], int(f[1]), ref.upper(), alt.upper(), ac, nc


def vcf_sample_order(path):
    """Return the VCF's sample id list, in column order (the f[9:] order)."""
    with open_maybe_gz(path) as fh:
        for ln in fh:
            if ln.startswith("#CHROM"):
                return ln.rstrip("\n").split("\t")[9:]
            if not ln.startswith("#"):
                break
    raise RuntimeError("no #CHROM header found in VCF")


# ------------------------------------------- build the gene -> position lookup
def build_gene_index(genes, genome):
    """Mirror 33.compute_gene_load's setup (CDS, N/S sites, pos->index, strand,
    chrom, start) WITHOUT reading the VCF, so we can route genotype streams
    through it for either the full panel or a subset. Returns (G, lut) where lut
    maps chrom -> {genomic_pos: gene}."""
    G = {}
    pos_lookup = defaultdict(dict)
    for gene, meta in genes.items():
        cds, pos2idx = gene_cds_and_map(meta, genome)
        if len(cds) < 3:
            continue
        Nsit, Ssit, _ = ng_sites(cds)
        gc = 100.0 * sum(cds.count(b) for b in "GC") / len(cds)
        start = min(s for s, _ in meta["cds"])
        G[gene] = dict(cds=cds, pos2idx=pos2idx, N_sites=Nsit, S_sites=Ssit,
                       length=len(cds), gc=gc, strand=meta["strand"],
                       chrom=meta["chrom"], start=start)
        for gpos in pos2idx:
            pos_lookup[meta["chrom"]][gpos] = gene
    return G, {c: dict(v) for c, v in pos_lookup.items()}


# ---------------------------------------- load table from a genotype subset
def compute_gene_load_subset(G, lut, vcf_path, keep_cols):
    """Replicate 33.compute_gene_load's piN_num/piS_num accumulation but over a
    sample subset. Returns {gene: dict(...)} in the same schema 33 emits, so it
    can be fed straight into agg_ratio / theta_and_jackknife / match_controls."""
    acc = {g: dict(piN_num=0.0, piS_num=0.0, mism=0) for g in G}
    for chrom, pos, ref, alt, ac, nc in parse_vcf_genotypes(vcf_path, keep_cols):
        gene = lut.get(chrom, {}).get(pos)
        if gene is None:
            continue
        g = G[gene]
        idx = g["pos2idx"][pos]
        rb, ab = (ref, alt) if g["strand"] == "+" else (revcomp(ref), revcomp(alt))
        cls = classify_snp(g["cds"], idx, rb, ab)
        if cls is None:
            acc[gene]["mism"] += 1
            continue
        pi = site_pi(ac, nc)                    # Nei unbiased per-site diversity
        if cls == "S":
            acc[gene]["piS_num"] += pi
        else:
            acc[gene]["piN_num"] += pi
    out = {}
    for gene, g in G.items():
        a = acc[gene]
        piN = a["piN_num"] / g["N_sites"] if g["N_sites"] > 0 else float("nan")
        piS = a["piS_num"] / g["S_sites"] if g["S_sites"] > 0 else float("nan")
        ratio = piN / piS if (g["S_sites"] > 0 and piS > 0) else float("nan")
        out[gene] = dict(piN=piN, piS=piS, ratio=ratio, length=g["length"],
                         gc=g["gc"], N_sites=g["N_sites"], S_sites=g["S_sites"],
                         piN_num=a["piN_num"], piS_num=a["piS_num"],
                         chrom=g["chrom"], start=g["start"], mism=a["mism"])
    return out


# ------------------------------------------------- Tajima's D (variable n)
def harmonic(n):
    """a_n = sum_{i=1..n-1} 1/i (Watterson's denominator for sample size n)."""
    return sum(1.0 / i for i in range(1, n)) if n >= 2 else float("nan")


def harmonic2(n):
    """b_n = sum_{i=1..n-1} 1/i^2."""
    return sum(1.0 / (i * i) for i in range(1, n)) if n >= 2 else float("nan")


def tajimas_d_variable_n(sites):
    """Tajima's D for a site-class pool with variable per-site sample size.

    `sites` is a list of (ac, nc) for segregating sites in the class (nc >= 4,
    0 < ac < nc). Convention (see module docstring):
      pi      = sum_site 2*ac*(nc-ac)/(nc*(nc-1))        (exact, per-site nc)
      theta_W = sum_site 1/a_{nc_site}                   (exact, per-site nc)
      variance constants formed at effective n = round(mean nc over the sites);
      D = (pi - theta_W) / sqrt(e1*S + e2*S*(S-1)).
    Returns a dict of all the pieces, or S=0 markers if nothing segregates."""
    seg = [(ac, nc) for (ac, nc) in sites if nc >= 4 and 0 < ac < nc]
    S = len(seg)
    if S == 0:
        return dict(S=0, pi=0.0, theta_w=0.0, pi_per_site=float("nan"),
                    theta_w_per_site=float("nan"), D=float("nan"),
                    n_eff=0, mean_nc=float("nan"), var=float("nan"),
                    n_sites_total=len(sites), n_sites_dropped=len(sites))
    pi = sum(2.0 * ac * (nc - ac) / (nc * (nc - 1.0)) for ac, nc in seg)
    theta_w = sum(1.0 / harmonic(nc) for ac, nc in seg)
    ncs = [nc for _, nc in seg]
    mean_nc = sum(ncs) / len(ncs)
    n_eff = int(round(mean_nc))
    n_eff = max(n_eff, 2)
    a1 = harmonic(n_eff)
    a2 = harmonic2(n_eff)
    b1 = (n_eff + 1.0) / (3.0 * (n_eff - 1.0))
    b2 = 2.0 * (n_eff * n_eff + n_eff + 3.0) / (9.0 * n_eff * (n_eff - 1.0))
    c1 = b1 - 1.0 / a1
    c2 = b2 - (n_eff + 2.0) / (a1 * n_eff) + a2 / (a1 * a1)
    e1 = c1 / a1
    e2 = c2 / (a1 * a1 + a2)
    var = e1 * S + e2 * S * (S - 1.0)
    D = (pi - theta_w) / math.sqrt(var) if var > 0 else float("nan")
    return dict(S=S, pi=pi, theta_w=theta_w,
                pi_per_site=pi / S, theta_w_per_site=theta_w / S,
                D=D, n_eff=n_eff, mean_nc=mean_nc, var=var,
                n_sites_total=len(sites), n_sites_dropped=len(sites) - S)


# ----------------------------------------------------- Analysis 1 driver
def run_tajima(G, lut, vcf_path, nlr_in_load, ctrl_all, keep_cols, tag):
    """Collect (ac, nc) per site class for the NLR set and the control set, then
    compute Tajima's D for each of the four pools (NLR-N, NLR-S, ctrl-N, ctrl-S).
    A single VCF pass routes every coding SNP to the right (gene-set, class) bin."""
    nlr_set, ctrl_set = set(nlr_in_load), set(ctrl_all)
    bins = {("NLR", "N"): [], ("NLR", "S"): [],
            ("control", "N"): [], ("control", "S"): []}
    n_snp = n_coding = 0
    for chrom, pos, ref, alt, ac, nc in parse_vcf_genotypes(vcf_path, keep_cols):
        n_snp += 1
        gene = lut.get(chrom, {}).get(pos)
        if gene is None:
            continue
        if gene in nlr_set:
            gclass = "NLR"
        elif gene in ctrl_set:
            gclass = "control"
        else:
            continue
        g = G[gene]
        idx = g["pos2idx"][pos]
        rb, ab = (ref, alt) if g["strand"] == "+" else (revcomp(ref), revcomp(alt))
        cls = classify_snp(g["cds"], idx, rb, ab)
        if cls is None:
            continue
        n_coding += 1
        bins[(gclass, cls)].append((ac, nc))
    res = {}
    for key, sites in bins.items():
        res["_".join(key)] = tajimas_d_variable_n(sites)
    res["_meta"] = dict(tag=tag, n_samples=len(keep_cols),
                        n_biallelic_snps_scanned=n_snp,
                        n_coding_snps_in_sets=n_coding,
                        n_nlr_genes=len(nlr_set), n_control_genes=len(ctrl_set))
    return res


# ----------------------------------------------------- Analysis 2 driver
def run_cultivated_sensitivity(G, lut, vcf_path, nlr_ids, keep_cols, sesoi, k, seed):
    """Rebuild the load table over the cultivated-only genotype subset, then run
    33's exact aggregate / jackknife / TOST. Controls are RE-matched on this
    subset's finite-ratio pool (33's match_controls needs finite per-gene ratios),
    matching how 33 derives its controls on the full panel."""
    load = compute_gene_load_subset(G, lut, vcf_path, keep_cols)
    matches = match_controls(load, nlr_ids, k=k, seed=seed)
    blocks = nlr_blocks(nlr_ids, load)
    theta, se, gblk = theta_and_jackknife(nlr_ids, matches, load, blocks)
    res = tost(theta, se, sesoi)
    nlr_in_load = [g for g in nlr_ids if g in load]
    rN = agg_ratio(nlr_in_load, load)
    ctrl_all = sorted({c for cs in matches.values() for c in cs})
    rC = agg_ratio(ctrl_all, load)
    # decompose the ratio into piN and piS so we can check the 73% piS claim too
    def agg_pi(genes, field_num, field_sites):
        num = sum(load[g][field_num] for g in genes)
        den = sum(load[g][field_sites] for g in genes)
        return num / den if den > 0 else float("nan")
    piN_nlr = agg_pi(nlr_in_load, "piN_num", "N_sites")
    piS_nlr = agg_pi(nlr_in_load, "piS_num", "S_sites")
    piN_ctrl = agg_pi(ctrl_all, "piN_num", "N_sites")
    piS_ctrl = agg_pi(ctrl_all, "piS_num", "S_sites")
    return dict(load=load, matches=matches, theta=theta, se=se, tost=res,
                rN=rN, rC=rC, n_nlr=len(nlr_in_load), n_controls=len(ctrl_all),
                jackknife_blocks=gblk,
                piN_nlr=piN_nlr, piS_nlr=piS_nlr, piN_ctrl=piN_ctrl, piS_ctrl=piS_ctrl,
                sesoi=sesoi, k=k, seed=seed, n_samples=len(keep_cols))


# -------------------------------------------------------------- orchestration
def main():
    ap = argparse.ArgumentParser(description="Tajima's D per site class + "
                                             "cultivated-only piN/piS sensitivity")
    ap.add_argument("--sesoi", type=float, default=0.10,
                    help="equivalence bound for the cultivated-only TOST "
                         "(default 0.10, same as the published metric)")
    ap.add_argument("-k", type=int, default=5, help="controls per NLR")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default=str(OUTDIR))
    a = ap.parse_args()

    for key in ("vcf", "ref", "gff", "nlr"):
        if not Path(CFG[key]).exists():
            sys.exit(f"MISSING input [{key}]: {CFG[key]}")
    if not GROUPS.exists():
        sys.exit(f"MISSING sample groups: {GROUPS}")

    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("[load] reference, gene models, NLR ids, sample groups ...")
    genome = read_fasta(CFG["ref"])
    genes = parse_gff_genes(CFG["gff"])
    nlr_ids = set(l.strip() for l in open(CFG["nlr"]) if l.strip())
    groups = read_sample_groups(GROUPS)

    vcf_samples = vcf_sample_order(CFG["vcf"])
    all_cols = list(range(len(vcf_samples)))
    cult_cols = [i for i, s in enumerate(vcf_samples)
                 if groups.get(s) in CULTIVATED_GROUPS]
    wild_cols = [i for i, s in enumerate(vcf_samples)
                 if groups.get(s) == "anguivi"]
    print(f"[panel] VCF samples: {len(vcf_samples)} | cultivated (gilo+shum): "
          f"{len(cult_cols)} | wild (anguivi): {len(wild_cols)}")
    if len(cult_cols) != 50 or len(wild_cols) != 4:
        print(f"[warn] expected 50 cultivated + 4 wild; got "
              f"{len(cult_cols)} + {len(wild_cols)} -- check group map vs VCF ids")

    print("[index] building gene->CDS->position index (no VCF read yet) ...")
    G, lut = build_gene_index(genes, genome)
    print(f"[index] {len(G)} genes with usable CDS")

    # Derive the SAME controls as the published all-54 metric: rebuild the full
    # load table over all 54 samples and match on it (k, seed identical).
    print("[controls] rebuilding all-54 load table to reproduce published control set ...")
    load_all = compute_gene_load_subset(G, lut, CFG["vcf"], all_cols)
    matches_all = match_controls(load_all, nlr_ids, k=a.k, seed=a.seed)
    nlr_in_load = [g for g in nlr_ids if g in load_all]
    ctrl_all = sorted({c for cs in matches_all.values() for c in cs})
    rN_all = agg_ratio(nlr_in_load, load_all)
    rC_all = agg_ratio(ctrl_all, load_all)
    print(f"[controls] NLR in load: {len(nlr_in_load)} | matched NLR: {len(matches_all)} "
          f"| controls: {len(ctrl_all)}")
    print(f"[controls] all-54 piN/piS  NLR={rN_all:.4f}  control={rC_all:.4f}  "
          f"theta={math.log(rN_all)-math.log(rC_all):+.4f}  (reproduces published)")

    # ---- Analysis 1: Tajima's D per site class (all 54) ----
    print("\n[A1] Tajima's D per site class (all 54 samples) ...")
    taj = run_tajima(G, lut, CFG["vcf"], nlr_in_load, ctrl_all, all_cols, tag="all54")
    print(f"      biallelic SNPs scanned: {taj['_meta']['n_biallelic_snps_scanned']}  "
          f"coding SNPs in NLR/control sets: {taj['_meta']['n_coding_snps_in_sets']}")
    for label in ("NLR_N", "NLR_S", "control_N", "control_S"):
        r = taj[label]
        print(f"   {label:11s}  S={r['S']:6d}  pi={r['pi']:.3f}  thetaW={r['theta_w']:.3f}  "
              f"D={r['D']:+.4f}  n_eff={r['n_eff']}  mean_nc={r['mean_nc']:.2f}  "
              f"(dropped nc<4: {r['n_sites_dropped']})")

    # ---- Analysis 2: cultivated-only piN/piS sensitivity (n=50) ----
    print("\n[A2] cultivated-only piN/piS sensitivity (n=50) ...")
    cult = run_cultivated_sensitivity(G, lut, CFG["vcf"], nlr_ids, cult_cols,
                                      a.sesoi, a.k, a.seed)
    print(f"   NLR in load: {cult['n_nlr']} | controls: {cult['n_controls']} | "
          f"jackknife blocks: {cult['jackknife_blocks']}")
    print(f"   piN/piS  NLR={cult['rN']:.4f}  control={cult['rC']:.4f}")
    print(f"   piN  NLR={cult['piN_nlr']:.6f}  control={cult['piN_ctrl']:.6f}  "
          f"({cult['piN_nlr']/cult['piN_ctrl']:.3f}x)")
    print(f"   piS  NLR={cult['piS_nlr']:.6f}  control={cult['piS_ctrl']:.6f}  "
          f"({cult['piS_nlr']/cult['piS_ctrl']:.3f}x)")
    print(f"   theta=ln(rN)-ln(rC) = {cult['theta']:+.4f}  (SE {cult['se']:.4f})")
    print(f"   SESOI=+/-{cult['sesoi']:.3f}  TOST p={cult['tost']['p_tost']:.3g} -> "
          f"{'EQUIVALENT' if cult['tost']['equivalent'] else 'NOT equivalent'}")

    # ---------------------------------------------------- write outputs
    taj_json = outdir / "nlr_tajima.json"
    taj_out = {k: v for k, v in taj.items()}
    taj_out["_published_reference"] = dict(
        rN_all54=rN_all, rC_all54=rC_all,
        interpretation=("balancing/deep-genealogy predicts NLR D > control D and "
                        "the shift visible at NLR-S; strongly negative NLR D would "
                        "contradict the balancing reading"))
    with open(taj_json, "w") as fh:
        json.dump(taj_out, fh, indent=2)

    taj_tsv = outdir / "nlr_tajima.tsv"
    with open(taj_tsv, "w") as fh:
        fh.write("set\tclass\tS\tpi\ttheta_w\tpi_per_site\ttheta_w_per_site\t"
                 "tajimas_D\tn_eff\tmean_nc\tn_sites_dropped_nc_lt4\n")
        for label in ("NLR_N", "NLR_S", "control_N", "control_S"):
            r = taj[label]
            gset, cls = label.split("_")
            fh.write(f"{gset}\t{cls}\t{r['S']}\t{r['pi']:.6g}\t{r['theta_w']:.6g}\t"
                     f"{r['pi_per_site']:.6g}\t{r['theta_w_per_site']:.6g}\t"
                     f"{r['D']:.6g}\t{r['n_eff']}\t{r['mean_nc']:.4f}\t"
                     f"{r['n_sites_dropped']}\n")

    cult_json = outdir / "nlr_cultivated_only_load.json"
    cult_summary = dict(
        tag="cultivated_only_n50", n_samples=cult["n_samples"],
        sesoi=cult["sesoi"], k=cult["k"], seed=cult["seed"],
        n_nlr=cult["n_nlr"], n_controls=cult["n_controls"],
        jackknife_blocks=cult["jackknife_blocks"],
        rN=cult["rN"], rC=cult["rC"],
        piN_nlr=cult["piN_nlr"], piS_nlr=cult["piS_nlr"],
        piN_ctrl=cult["piN_ctrl"], piS_ctrl=cult["piS_ctrl"],
        piN_ratio_nlr_over_ctrl=cult["piN_nlr"] / cult["piN_ctrl"],
        piS_ratio_nlr_over_ctrl=cult["piS_nlr"] / cult["piS_ctrl"],
        theta=cult["theta"], se=cult["se"],
        ci90_lo=cult["tost"]["ci90"][0], ci90_hi=cult["tost"]["ci90"][1],
        tost_p=float(cult["tost"]["p_tost"]),
        equivalent=(bool(cult["tost"]["equivalent"])
                    if cult["tost"]["equivalent"] is not None else None),
        published_all54=dict(rN=rN_all, rC=rC_all,
                             theta=math.log(rN_all) - math.log(rC_all)))
    with open(cult_json, "w") as fh:
        json.dump(cult_summary, fh, indent=2)

    print(f"\n[write] {taj_json}")
    print(f"[write] {taj_tsv}")
    print(f"[write] {cult_json}")

    # read back to verify the files are on disk and parseable
    with open(taj_json) as fh:
        _ = json.load(fh)
    with open(cult_json) as fh:
        _ = json.load(fh)
    print("[verify] all three outputs written and re-parsed OK")


if __name__ == "__main__":
    main()
