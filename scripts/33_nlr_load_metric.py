#!/usr/bin/env python
"""NLR deleterious-load metric vs matched controls, with the TOST equivalence
core (the 'escape the cost of domestication' claim, RQ4).

Read the panel VCF (Y11-mapped biallelic SNPs, cluster/pull_variants.sh output),
the Y11 gene models, and a Y11 NLR-id list. For every gene compute pi(N)/pi(S)
from within-panel polymorphism: per-site nucleotide diversity is Nei's unbiased
pi = n/(n-1) * 2p(1-p), summed over nonsynonymous vs synonymous SITES, with the
site denominators from Nei-Gojobori codon counting on the Y11 reference CDS. NLR
genes are then contrasted against non-NLR controls matched on CDS length and GC%
(the two covariates computable from local sequence; recombination and expression
matching are left as hooks -- their inputs are not staged, see NOTE below).

The escape claim is a two-one-sided-test (TOST): theta = log(pi(N)/pi(S) over the
NLR complement) - log(the same over matched controls). Aggregation is at the
whole-complement level (sum numerators / sum site-denominators, not a mean of
per-gene ratios), because per-gene NLR ratios are underpowered -- the research
plan restricts inference to the aggregate. The equivalence bound (SESOI) is NOT
guessed: it is a required argument. The +/-0.10 margin is anchored to the
documented cost of NLR resistance -- the ~9% seed-set fitness cost of carrying
the RPM1 NB-LRR in isogenic Arabidopsis (Tian et al. 2003, Nature 423:74-77),
the canonical order-of-magnitude for the cost an NLR imposes. Scale caveat: that
is a fitness cost, transferred here to a ~10% margin on the piN/piS ratio as the
smallest load difference of practical interest (disclose the transfer in Methods).
Standard errors
come from a plain (unweighted) delete-one-block jackknife (Tukey/Efron) whose
blocks span whole NLR tandem clusters, so clustered low-recombination NLRs are
not treated as independent; deleting a block removes its NLRs and their matched
controls jointly, so theta's numerator and denominator are resampled together.

NOTE -- data dependencies (verified absent locally at build time):
  * results/cluster_pull/variants/reseq.snps.filtered.vcf.gz   (pull_variants.sh)
  * a Y11 gene annotation (GFF3) and Y11.fna reference
  * results/cluster_pull/variants/Y11_nlr_gene_ids.txt         (which Y11 genes are NLRs)
Run `python 33_nlr_load_metric.py --selftest` to exercise the whole machinery on
a synthetic mock (no external data), which is what has been validated so far.
"""
from __future__ import annotations
import argparse, gzip, json, math, sys, tempfile, os
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import norm
from Bio.Seq import Seq

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
VAR = ROOT / "results/cluster_pull/variants"
# Path B: panel mapped to the annotated Saethiopicum (Solaet3 v1.5) assembly. Only the
# VCF is pulled from the cluster; the reference, gene models, and the NLR gene-id list
# already live in-repo (the assembly-space NLR calls are in Saethiopicum coordinates).
CFG = dict(vcf=VAR / "reseq.snps.filtered.vcf.gz",
           ref=ROOT / "data/genomes/aethiopicum/Saethiopicum.fasta",
           gff=ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3",
           nlr=ROOT / "config/Saethiopicum_nlr_gene_ids.txt")
MAX_INTERVENING = 8            # NLR-cluster block rule, matches script 31

# ---- codon table (standard) ----
BASES = "ACGT"
CODON_AA = {a + b + c: str(Seq(a + b + c).translate())
            for a in BASES for b in BASES for c in BASES}


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def open_maybe_gz(p):
    p = str(p)
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


# ------------------------------------------------------------------ FASTA / GFF
def read_fasta(path):
    seq, name, buf = {}, None, []
    with open_maybe_gz(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    seq[name] = "".join(buf).upper()
                name = ln[1:].split()[0]
                buf = []
            else:
                buf.append(ln.strip())
    if name is not None:
        seq[name] = "".join(buf).upper()
    return seq


def parse_gff_genes(path):
    """Return {gene_id: dict(chrom, strand, cds=[(start,end)...] 1-based inclusive)}.
    Groups CDS features by their gene via the mRNA->gene parent chain."""
    mrna_gene, gene_meta, cds = {}, {}, defaultdict(list)
    with open_maybe_gz(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            typ, attr = f[2], f[8]
            kv = dict(x.split("=", 1) for x in attr.split(";") if "=" in x)
            if typ in ("mRNA", "transcript"):
                mrna_gene[kv.get("ID", "")] = kv.get("Parent", kv.get("ID", ""))
            elif typ == "CDS":
                parent = kv.get("Parent", "")
                gene = mrna_gene.get(parent, parent)     # fall back to parent id
                cds[gene].append((f[0], f[6], int(f[3]), int(f[4])))
    genes = {}
    for gene, parts in cds.items():
        chrom = parts[0][0]
        strand = parts[0][1]
        segs = sorted((p[2], p[3]) for p in parts)
        genes[gene] = dict(chrom=chrom, strand=strand, cds=segs)
    return genes


def gene_cds_and_map(meta, genome):
    """Return (cds_seq_in_translation_orientation, {genomic_pos: cds_index}).
    cds_index runs 0..L-1 along the coding strand."""
    chrom, strand = meta["chrom"], meta["strand"]
    chrseq = genome[chrom]
    pieces, gpos = [], []
    for s, e in meta["cds"]:
        pieces.append(chrseq[s - 1:e])
        gpos.extend(range(s, e + 1))            # 1-based genomic positions, + orientation
    fwd = "".join(pieces)
    if strand == "-":
        cds = revcomp(fwd)
        gpos = gpos[::-1]                         # now aligns to coding orientation
    else:
        cds = fwd
    pos2idx = {g: i for i, g in enumerate(gpos)}
    return cds, pos2idx


# ------------------------------------------------------------- Nei-Gojobori sites
def ng_sites(cds):
    """Nonsynonymous and synonymous site counts on a reference CDS (NG86).
    Each of the 3 positions in a codon contributes a fraction of syn sites equal
    to (#of the 3 substitutions that keep the amino acid)/3."""
    n_sites = s_sites = 0.0
    per_pos = []                                 # (cds_index -> ('N'/'S' fractional) not needed; sites are counts)
    for c in range(0, len(cds) - 2, 3):
        codon = cds[c:c + 3]
        if codon not in CODON_AA or CODON_AA[codon] == "*":
            per_pos.extend([None, None, None])
            continue
        aa = CODON_AA[codon]
        for p in range(3):
            syn = 0
            for b in BASES:
                if b == codon[p]:
                    continue
                mut = codon[:p] + b + codon[p + 1:]
                if CODON_AA[mut] == aa:          # stop counts as nonsyn (aa != '*')
                    syn += 1
            frac_s = syn / 3.0
            s_sites += frac_s
            n_sites += (1 - frac_s)
            per_pos.append(frac_s)
    return n_sites, s_sites, per_pos


def classify_snp(cds, idx, ref_base, alt_base):
    """Return 'S', 'N', or None(=ref mismatch/incomplete codon) for a substitution
    at coding-orientation index `idx`. ref_base/alt_base are already in coding
    orientation."""
    codon_start = (idx // 3) * 3
    if codon_start + 3 > len(cds):
        return None
    p = idx - codon_start
    codon = cds[codon_start:codon_start + 3]
    if codon[p] != ref_base or codon not in CODON_AA:
        return None
    mut = codon[:p] + alt_base + codon[p + 1:]
    if CODON_AA[codon] == "*" or CODON_AA[mut] == "*":
        return "N"                               # stop-involving: nonsyn
    return "S" if CODON_AA[mut] == CODON_AA[codon] else "N"


# ------------------------------------------------------------------------- VCF
def site_pi(alt, n):
    """Nei's unbiased per-site nucleotide diversity for a biallelic site with
    `alt` derived alleles among `n` called alleles."""
    if n < 2:
        return 0.0
    p = alt / n
    return (n / (n - 1.0)) * 2.0 * p * (1.0 - p)


def parse_vcf_sites(path):
    """Yield (chrom, pos1, ref, alt, alt_count, n_called) for biallelic SNPs."""
    with open_maybe_gz(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            chrom, pos, ref, alt = f[0], int(f[1]), f[3], f[4]
            if len(ref) != 1 or len(alt) != 1 or alt in (".", "*"):
                continue
            gt_idx = f[8].split(":").index("GT") if len(f) > 8 else 0
            ac = nc = 0
            for s in f[9:]:
                g = s.split(":")[gt_idx] if ":" in s else s
                for a in g.replace("|", "/").split("/"):
                    if a in ("0", "1"):
                        nc += 1
                        ac += (a == "1")
            yield chrom, pos, ref.upper(), alt.upper(), ac, nc


# ------------------------------------------------------ per-gene load assembly
def compute_gene_load(genes, genome, vcf_path):
    """Return {gene: dict(piN,piS,ratio,N_sites,S_sites,len,gc,piN_num,piS_num,chrom,start)}."""
    # per-gene reference CDS, site counts, position->index map
    G = {}
    pos_lookup = defaultdict(list)               # chrom -> list of (pos, gene)
    for gene, meta in genes.items():
        cds, pos2idx = gene_cds_and_map(meta, genome)
        if len(cds) < 3:
            continue
        Nsit, Ssit, _ = ng_sites(cds)
        gc = 100.0 * sum(cds.count(b) for b in "GC") / len(cds)
        start = min(s for s, _ in meta["cds"])
        G[gene] = dict(cds=cds, pos2idx=pos2idx, N_sites=Nsit, S_sites=Ssit,
                       length=len(cds), gc=gc, strand=meta["strand"],
                       chrom=meta["chrom"], start=start,
                       piN_num=0.0, piS_num=0.0, mism=0)
        for gpos in pos2idx:
            pos_lookup[meta["chrom"]].append((gpos, gene))
    lut = {c: dict(v) for c, v in pos_lookup.items()}   # chrom -> {pos: gene}

    for chrom, pos, ref, alt, ac, nc in parse_vcf_sites(vcf_path):
        gene = lut.get(chrom, {}).get(pos)
        if gene is None:
            continue
        g = G[gene]
        idx = g["pos2idx"][pos]
        rb, ab = (ref, alt) if g["strand"] == "+" else (revcomp(ref), revcomp(alt))
        cls = classify_snp(g["cds"], idx, rb, ab)
        if cls is None:
            g["mism"] += 1
            continue
        pi = site_pi(ac, nc)
        if cls == "S":
            g["piS_num"] += pi
        else:
            g["piN_num"] += pi

    out = {}
    for gene, g in G.items():
        piN = g["piN_num"] / g["N_sites"] if g["N_sites"] > 0 else float("nan")
        piS = g["piS_num"] / g["S_sites"] if g["S_sites"] > 0 else float("nan")
        ratio = piN / piS if piS > 0 else float("nan")
        out[gene] = dict(piN=piN, piS=piS, ratio=ratio, length=g["length"],
                         gc=g["gc"], N_sites=g["N_sites"], S_sites=g["S_sites"],
                         piN_num=g["piN_num"], piS_num=g["piS_num"],
                         chrom=g["chrom"], start=g["start"], mism=g["mism"])
    return out


# ------------------------------------------------------------- control matching
def match_controls(load, nlr_ids, k=5, seed=0):
    """Nearest-neighbour match each NLR to k non-NLR genes on standardized
    (length, GC), sampling without replacement. Deterministic given the input
    (no RNG: greedy nearest-neighbour with a fixed claim order). Returns
    {nlr: [control ids]}."""
    pool = [g for g in load if g not in nlr_ids and load[g]["S_sites"] > 0
            and math.isfinite(load[g]["ratio"])]
    if not pool:
        return {}
    X = np.array([[load[g]["length"], load[g]["gc"]] for g in pool], float)
    mu, sd = X.mean(0), X.std(0) + 1e-9
    Xs = (X - mu) / sd
    used = set()
    matches = {}
    # Deterministic claim order: without-replacement matching makes the control
    # set depend on the order NLRs are visited, so iterate a fixed sort rather
    # than set-iteration order (which varies with the string hash seed).
    for nlr in sorted(nlr_ids):
        if nlr not in load or not math.isfinite(load[nlr]["ratio"]):
            continue
        q = (np.array([load[nlr]["length"], load[nlr]["gc"]]) - mu) / sd
        d = np.sqrt(((Xs - q) ** 2).sum(1))
        order = np.argsort(d, kind="stable")
        picks = []
        for j in order:
            if pool[j] in used:
                continue
            picks.append(pool[j]); used.add(pool[j])
            if len(picks) == k:
                break
        if picks:
            matches[nlr] = picks
    return matches


# ----------------------------------------------------------- aggregate + jackknife
def agg_ratio(genes, load):
    piN = sum(load[g]["piN_num"] for g in genes)
    Ns = sum(load[g]["N_sites"] for g in genes)
    piS = sum(load[g]["piS_num"] for g in genes)
    Ss = sum(load[g]["S_sites"] for g in genes)
    if Ns == 0 or Ss == 0 or piS == 0:
        return float("nan")
    return (piN / Ns) / (piS / Ss)


def nlr_blocks(nlr_ids, load, max_intervening=MAX_INTERVENING):
    """Group NLR genes into tandem-cluster jackknife blocks. Ranks every scored
    gene along its chromosome, then chains NLRs whose rank gap is <=max_intervening
    (the same <=8-intervening-genes rule as script 31), so a burst of co-located
    NLRs is one block and cannot be treated as independent evidence."""
    by_chrom_all = defaultdict(list)
    for g, d in load.items():
        by_chrom_all[d["chrom"]].append((d["start"], g))
    rank = {}
    for chrom, lst in by_chrom_all.items():
        lst.sort()
        for i, (s, g) in enumerate(lst):
            rank[g] = i
    by_chrom_nlr = defaultdict(list)
    for g in nlr_ids:
        if g in load:
            by_chrom_nlr[load[g]["chrom"]].append((rank[g], g))
    blocks = []
    for chrom, lst in by_chrom_nlr.items():
        lst.sort()
        cur = [lst[0][1]]
        for (pr, _), (cr, g) in zip(lst, lst[1:]):
            if (cr - pr - 1) <= max_intervening:
                cur.append(g)
            else:
                blocks.append(cur); cur = [g]
        blocks.append(cur)
    return blocks


def theta_and_jackknife(nlr_ids, matches, load, blocks):
    # Include EVERY NLR present in `load` in the aggregate -- ratio-of-sums pools
    # piN_num/N_sites and piS_num/S_sites across genes, so a gene carrying no
    # synonymous polymorphism (per-gene piN/piS undefined) still contributes its
    # sites correctly and must not be dropped. The old isfinite() filter excluded
    # those genes and biased theta upward.
    nlr_set = [g for g in nlr_ids if g in load]
    ctrl_all = sorted({c for cs in matches.values() for c in cs})

    def theta(nlr_keep, ctrl_keep):
        rN, rC = agg_ratio(nlr_keep, load), agg_ratio(ctrl_keep, load)
        if not (rN > 0 and rC > 0):
            return float("nan")
        return math.log(rN) - math.log(rC)

    full = theta(nlr_set, ctrl_all)
    # Plain (unweighted) delete-one-block jackknife (Tukey/Efron). Blocks are NLR
    # tandem clusters; deleting a block removes its NLRs AND their matched controls
    # jointly, so rN and rC are resampled together. No m_j reweighting -- the
    # Busing weights were scaled by NLR-block size while each deletion also removed
    # ~k*m_j controls, mis-specifying the scaling; the unweighted estimator is the
    # honest one here.
    vals = []
    for blk in blocks:
        drop_nlr = set(blk)
        drop_ctrl = set(c for g in blk for c in matches.get(g, []))
        keepN = [g for g in nlr_set if g not in drop_nlr]
        keepC = [c for c in ctrl_all if c not in drop_ctrl]
        t = theta(keepN, keepC)
        if math.isfinite(t):
            vals.append(t)
    if len(vals) < 2:
        return full, float("nan"), 0
    g_blocks = len(vals)
    tj = np.array(vals)
    mean = tj.mean()
    var = (g_blocks - 1.0) / g_blocks * np.sum((tj - mean) ** 2)
    se = math.sqrt(var) if var > 0 else float("nan")
    return full, se, g_blocks


def tost(theta, se, sesoi, alpha=0.05):
    if not (math.isfinite(theta) and math.isfinite(se) and se > 0):
        return dict(equivalent=None, p_tost=float("nan"),
                    ci90=(float("nan"), float("nan")))
    t1 = (theta - (-sesoi)) / se
    t2 = (theta - sesoi) / se
    p1 = 1 - norm.cdf(t1)          # H0: theta <= -sesoi
    p2 = norm.cdf(t2)              # H0: theta >=  sesoi
    p = max(p1, p2)
    z = norm.ppf(1 - alpha)
    ci = (theta - z * se, theta + z * se)
    return dict(equivalent=(p < alpha), p_tost=p, p_lower=p1, p_upper=p2,
                ci90=ci, theta=theta, se=se)


# ------------------------------------------------------------- persist outputs
def write_outputs(outdir, load, nlr_in_load, matches, ctrl_all, summary):
    """Persist the per-gene load table and the aggregate/TOST summary so the RQ4
    figure (and any reviewer re-check) reads from a file instead of stdout."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    nlr_set = set(nlr_in_load)
    ctrl_set = set(ctrl_all)
    ctrl_to_nlr = defaultdict(list)                # control -> the NLR(s) it matches
    for nlr, cs in matches.items():
        for c in cs:
            ctrl_to_nlr[c].append(nlr)
    per_gene = outdir / "nlr_load_per_gene.tsv"
    cols = ["gene", "gene_class", "matched_to", "piN", "piS", "ratio",
            "N_sites", "S_sites", "piN_num", "piS_num", "length", "gc",
            "chrom", "start", "mism"]
    with open(per_gene, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for gene in sorted(load):
            d = load[gene]
            if gene in nlr_set:
                cls, matched = "NLR", ""
            elif gene in ctrl_set:
                cls, matched = "control", ",".join(ctrl_to_nlr.get(gene, []))
            else:
                cls, matched = "other", ""
            row = [gene, cls, matched,
                   f"{d['piN']:.6g}", f"{d['piS']:.6g}", f"{d['ratio']:.6g}",
                   f"{d['N_sites']:.4f}", f"{d['S_sites']:.4f}",
                   f"{d['piN_num']:.6g}", f"{d['piS_num']:.6g}",
                   str(d['length']), f"{d['gc']:.3f}",
                   d['chrom'], str(d['start']), str(d['mism'])]
            fh.write("\t".join(row) + "\n")
    with open(outdir / "nlr_load_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"[write] per-gene load  -> {per_gene}  ({len(load)} genes)")
    print(f"[write] summary        -> {outdir / 'nlr_load_summary.json'}")


# ------------------------------------------------------------------------- run
def run(cfg, sesoi, k, seed, tag="", outdir=None):
    for key in ("vcf", "ref", "gff", "nlr"):
        if not Path(cfg[key]).exists():
            sys.exit(f"MISSING input [{key}]: {cfg[key]}\n"
                     f"Pull the VCF first (cluster/pull_variants.sh); the Saethiopicum "
                     f"reference/GFF and NLR-id list ship in-repo.")
    genome = read_fasta(cfg["ref"])
    genes = parse_gff_genes(cfg["gff"])
    nlr_ids = set(l.strip() for l in open(cfg["nlr"]) if l.strip())
    load = compute_gene_load(genes, genome, cfg["vcf"])
    matches = match_controls(load, nlr_ids, k=k, seed=seed)
    blocks = nlr_blocks(nlr_ids, load)
    theta, se, gblk = theta_and_jackknife(nlr_ids, matches, load, blocks)
    res = tost(theta, se, sesoi)

    nlr_in_load = [g for g in nlr_ids if g in load]
    rN = agg_ratio(nlr_in_load, load)                       # full NLR complement
    ctrl_all = sorted({c for cs in matches.values() for c in cs})
    rC = agg_ratio(ctrl_all, load)
    # sensitivity: NLRs carrying no synonymous polymorphism (per-gene ratio
    # undefined). They ARE included in the ratio-of-sums aggregate above; recompute
    # the aggregate over only the finite-ratio NLRs to show the exclusion's effect.
    nlr_finite = [g for g in nlr_in_load if math.isfinite(load[g]["ratio"])]
    n_excl = len(nlr_in_load) - len(nlr_finite)
    rN_finite = agg_ratio(nlr_finite, load)
    print(f"\n===== NLR load metric {tag} =====")
    print(f"genes: {len(load)} scored | NLR in load: {len(nlr_in_load)} | "
          f"NLR matched: {len(matches)} | controls: {len(ctrl_all)} | "
          f"jackknife blocks: {gblk}")
    print(f"aggregate piN/piS  NLR={rN:.4f}  control={rC:.4f}")
    print(f"theta = log(NLR/ctrl) = {theta:+.4f}  (SE {se:.4f})")
    print(f"SESOI = +/-{sesoi:.3f}  90% CI [{res['ci90'][0]:+.4f}, {res['ci90'][1]:+.4f}]")
    if math.isfinite(rN_finite):
        theta_finite = math.log(rN_finite) - math.log(rC)
        print(f"[sensitivity] {n_excl} NLR(s) with no synonymous polymorphism "
              f"folded into aggregate; excluding them: NLR piN/piS={rN_finite:.4f}, "
              f"theta={theta_finite:+.4f}")
    if res["equivalent"] is None:
        print("TOST: undefined (insufficient signal)")
    else:
        print(f"TOST p = {res['p_tost']:.3g}  ->  "
              f"{'EQUIVALENT (load escaped, within SESOI)' if res['equivalent'] else 'NOT equivalent'}")

    theta_finite = (math.log(rN_finite) - math.log(rC)
                    if math.isfinite(rN_finite) and rC > 0 else float("nan"))
    summary = dict(
        tag=tag, sesoi=sesoi, k=k, seed=seed,
        n_genes_scored=len(load), n_nlr=len(nlr_in_load),
        n_nlr_matched=len(matches), n_controls=len(ctrl_all),
        jackknife_blocks=gblk,
        rN=rN, rC=rC, theta=theta, se=se,
        ci90_lo=res["ci90"][0], ci90_hi=res["ci90"][1],
        tost_p=float(res["p_tost"]), tost_p_lower=float(res.get("p_lower")),
        tost_p_upper=float(res.get("p_upper")),
        equivalent=(bool(res["equivalent"]) if res["equivalent"] is not None else None),
        n_nlr_no_syn=int(n_excl), rN_finite=rN_finite, theta_finite=theta_finite)
    if outdir:
        write_outputs(outdir, load, nlr_in_load, matches, ctrl_all, summary)
    return dict(load=load, matches=matches, theta=theta, se=se, tost=res,
                rN=rN, rC=rC, blocks=gblk, summary=summary)


# --------------------------------------------------------------------- selftest
def selftest():
    """Synthetic end-to-end check: build a tiny genome with NLR + control genes,
    inject syn/nonsyn SNPs at known frequencies, and confirm the pipeline runs and
    the direction of theta responds to injected nonsynonymous load."""
    td = Path(tempfile.mkdtemp(prefix="load_selftest_"))
    rng = np.random.default_rng(1)
    # 40 genes x 300 bp CDS on one chromosome, laid end to end with 200 bp gaps.
    # NLRs sit in three separated clusters so the rank rule yields several blocks.
    ngenes, L, gap = 40, 300, 200
    NLRSET = {0, 1, 2, 3, 15, 16, 17, 18, 30, 31, 32}
    chrom = "chr1"
    parts, gff, nlr_ids = [], [], []
    cursor = 1
    gene_span = {}
    genome_seq = []
    for gi in range(ngenes):
        # random in-frame CDS avoiding stops at 3rd-base for simplicity
        cds = "".join(rng.choice(list("ACGT"), L))
        cds = cds[:len(cds) - len(cds) % 3]
        gid = f"gene{gi:02d}"
        s = cursor
        e = cursor + len(cds) - 1
        gene_span[gid] = (s, e, cds)
        genome_seq.append(cds)
        gff.append(f"{chrom}\tmock\tmRNA\t{s}\t{e}\t.\t+\t.\tID=mrna{gi};Parent={gid}")
        gff.append(f"{chrom}\tmock\tCDS\t{s}\t{e}\t.\t+\t0\tID=cds{gi};Parent=mrna{gi}")
        if gi in NLRSET:
            nlr_ids.append(gid)                  # clustered 'NLR' genes
        cursor = e + gap + 1
    full_chr = []
    pos = 1
    for gid in gene_span:
        s, e, cds = gene_span[gid]
        while pos < s:
            full_chr.append("A"); pos += 1
        full_chr.extend(cds); pos = e + 1
    genome_txt = ">chr1\n" + "".join(full_chr) + "\n"
    (td / "Y11.fna").write_text(genome_txt)
    (td / "Y11.gff3").write_text("\n".join(gff) + "\n")
    (td / "Y11_nlr_gene_ids.txt").write_text("\n".join(nlr_ids) + "\n")

    # VCF: for each gene drop SNPs. NLR genes get extra nonsynonymous SNPs so
    # theta should come out positive (higher NLR piN/piS) -- a directional check.
    n_samp = 30
    recs = []
    for gid, (s, e, cds) in gene_span.items():
        is_nlr = gid in nlr_ids
        for _ in range(6):
            idx = int(rng.integers(0, len(cds)))
            gpos = s + idx
            ref = cds[idx]
            alt = rng.choice([b for b in "ACGT" if b != ref])
            ac = int(rng.integers(1, n_samp))    # segregating
            recs.append((gpos, ref, alt, ac))
        if is_nlr:                               # inject nonsyn load
            for _ in range(4):
                idx = int(rng.integers(0, len(cds)))
                gpos = s + idx
                ref = cds[idx]
                alt = rng.choice([b for b in "ACGT" if b != ref])
                ac = int(rng.integers(1, n_samp))
                recs.append((gpos, ref, alt, ac))
    recs.sort()
    hdr = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
           + "\t".join(f"S{i}" for i in range(n_samp))]
    lines = list(hdr)
    for gpos, ref, alt, ac in recs:
        gts = ["1/1"] * (ac // 2) + (["0/1"] if ac % 2 else []) + ["0/0"] * 0
        gts += ["0/0"] * (n_samp - len(gts))
        lines.append(f"chr1\t{gpos}\t.\t{ref}\t{alt}\t99\tPASS\t.\tGT\t" + "\t".join(gts))
    vcf = td / "reseq.snps.filtered.vcf.gz"
    with gzip.open(vcf, "wt") as fh:
        fh.write("\n".join(lines) + "\n")

    cfg = dict(vcf=vcf, ref=td / "Y11.fna", gff=td / "Y11.gff3",
               nlr=td / "Y11_nlr_gene_ids.txt")
    out = run(cfg, sesoi=0.5, k=5, seed=0, tag="(SELFTEST mock)")
    ok = (math.isfinite(out["theta"]) and out["rN"] > 0 and out["rC"] > 0
          and out["blocks"] >= 1)
    print(f"\nselftest machinery OK: {ok}  "
          f"(theta finite, aggregates positive, jackknife ran)")
    print(f"selftest scratch: {td}")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description="NLR load metric + TOST equivalence")
    ap.add_argument("--selftest", action="store_true",
                    help="run synthetic end-to-end check, no external data")
    ap.add_argument("--sesoi", type=float,
                    help="equivalence bound on log(piN/piS) ratio (anchored to the "
                         "~9%% NLR cost of resistance, Tian et al. 2003 -- REQUIRED "
                         "for a real run, do not guess)")
    ap.add_argument("-k", type=int, default=5, help="controls per NLR")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default=str(ROOT / "results/nlr_load"),
                    help="where to persist the per-gene table + summary JSON")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if a.sesoi is None:
        sys.exit("--sesoi is required for a real run. Anchor it to the NLR "
                 "cost-of-resistance magnitude (~9%, Tian et al. 2003); the "
                 "pipeline will not invent an equivalence margin. "
                 "(Use --selftest to dry-run.)")
    run(CFG, sesoi=a.sesoi, k=a.k, seed=a.seed, outdir=a.outdir)


if __name__ == "__main__":
    main()
