#!/usr/bin/env python
"""RQ5 Stage C: map diversifying-selected NLR codons onto the AlphaFold model and
test whether they concentrate on the LRR recognition surface.

The chain of coordinates this script has to reconcile:

  MEME/FUBAR site  ->  codon column of the clade's *trimmed* codon alignment
  (`<clade>.codon.fasta`, script 33 A3). `selected_sites.tsv` (script 36) gives
  those columns as `aln_site` (1-based).

  trimmed column   ->  residue of the clade *representative* protein. trimAl
  dropped columns, so a naive gap-count is wrong: the surviving columns are a
  subsequence of the full rep protein. We recover the true residue numbers by
  walking the rep's non-gap trimmed codons (translated) forward along the rep's
  full-length protein (`<clade>.pep.faa`), which the ColabFold PDB numbers 1..N.

  rep residue      ->  structure. From the relaxed rank_001 PDB we read pLDDT
  (B-factor) and compute per-residue relative solvent accessibility (Biopython
  Shrake-Rupley / Tien 2013 maxASA).

LRR region: plant LRRs are too divergent for the Pfam LRR HMMs (LRR_1/4/8) to
catch reliably -- most reps show has_LRR=0 -- so we define the LRR region by NLR
domain architecture instead: everything C-terminal of the NB-ARC domain (whose
end we take from the hmmsearch NB-ARC domtbl, PF00931). Any Pfam LRR hits are
parsed and reported as confirmation/coverage, not used as the boundary.

Three nested one-sided questions, each a 2x2 among confidently-placed
(pLDDT >= 70), mappable tested columns, per clade (Fisher) and pooled across
clades (Cochran-Mantel-Haenszel, stratified by clade):
  T1 regional : selected enriched in the LRR region vs the rest of the receptor?
  T2 surface  : *within* the LRR, selected enriched on the exposed surface?
  T3 combined : selected enriched on the LRR-exposed surface vs everything else?
The arms-race prediction is T1 and T2 (hence T3) all positive.

Runs on whatever clades already have a folded PDB, so it can be exercised while
the Stage B batch is still folding and re-run to completion afterwards.

Outputs (results/nlr_selection/):
  lrr_surface_sites.tsv   one row per mapped, confident tested column
  lrr_enrichment.tsv      per-clade 2x2 counts + Fisher OR/p for T1/T2/T3,
                          plus an AGGREGATE row (pooled counts + CMH OR/p)
  ../figures/Fig10_lrr_surface_enrichment.{pdf,png}
"""
from __future__ import annotations
import argparse, csv, sys, glob, re, math
from pathlib import Path
from collections import defaultdict

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
SELDIR = ROOT / "results/nlr_selection"
AFDIR = SELDIR / "alphafold"
DOMDIR = ROOT / "results/cluster_pull/nlr/out"
REPS = ROOT / "config/nlr_clade_reps.tsv"
SITES = SELDIR / "selected_sites.tsv"
SITES_OUT = SELDIR / "lrr_surface_sites.tsv"
ENRICH_OUT = SELDIR / "lrr_enrichment.tsv"
FIG = ROOT / "results/figures/Fig10_lrr_surface_enrichment"

# Tien et al. 2013 (PLoS ONE 8:e80635) theoretical maxASA, per residue (A^2).
MAXASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
CODON = {  # standard table, only what we need to translate rep codons
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}


def read_fasta(path):
    d, name, seq = {}, None, []
    for ln in open(path):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            if name:
                d[name] = "".join(seq)
            name, seq = ln[1:].split()[0], []
        else:
            seq.append(ln)
    if name:
        d[name] = "".join(seq)
    return d


def translate_codon(c):
    return CODON.get(c.upper(), "X")


def trimmedcol_to_residue(rep_full_prot, rep_codon_row):
    """Return list mapping trimmed codon column (0-based) -> full-protein residue
    number (1-based), or None where the rep is gapped at that column.

    The rep's non-gap trimmed codons translate to an ordered subsequence of the
    full protein; greedy forward matching recovers each one's residue number."""
    codons = [rep_codon_row[i:i + 3] for i in range(0, len(rep_codon_row), 3)]
    mapping = [None] * len(codons)
    j = 0  # pointer into full protein (0-based)
    n = len(rep_full_prot)
    for col, c in enumerate(codons):
        if c == "---" or "-" in c:
            continue
        aa = translate_codon(c)
        # advance to the next matching residue; tolerate a translation-table 'X'
        start = j
        while j < n and rep_full_prot[j] != aa and aa != "X":
            j += 1
        if j >= n:  # no forward match (shouldn't happen for a true subsequence)
            j = start
            mapping[col] = None
            continue
        mapping[col] = j + 1  # 1-based residue number
        j += 1
    return mapping


def parse_pdb(pdb_path):
    """Return {res_number: (resname, plddt)} from CA records and a Biopython
    Structure for SASA."""
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("rep", str(pdb_path))
    model = struct[0]
    ShrakeRupley().compute(model, level="R")  # per-residue SASA
    out = {}
    for chain in model:
        for res in chain:
            if res.id[0] != " ":  # skip het/water
                continue
            num = res.id[1]
            resname = res.resname
            ca = res["CA"] if res.has_id("CA") else next(iter(res))
            plddt = ca.get_bfactor()
            sasa = getattr(res, "sasa", 0.0)
            rsasa = sasa / MAXASA[resname] if resname in MAXASA else None
            out[num] = (resname, plddt, rsasa)
    return out


def nbarc_end(species, gene):
    """Max NB-ARC envelope end (residue) for a gene from the PF00931 domtbl."""
    f = DOMDIR / f"{species}.NB-ARC.domtbl"
    end = 0
    if not f.exists():
        return None
    for ln in open(f):
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        if p[0] == gene:
            end = max(end, int(p[20]))  # env_to (col 21, 0-based 20)
    return end or None


def lrr_hit_span(species, gene):
    """Union residue coverage of Pfam LRR (LRR_1/4/8) envelopes -- reporting only."""
    cov = set()
    for tag in ("LRR1", "LRR4", "LRR8"):
        f = DOMDIR / f"{species}.{tag}.domtbl"
        if not f.exists():
            continue
        for ln in open(f):
            if ln.startswith("#") or not ln.strip():
                continue
            p = ln.split()
            if p[0] == gene:
                cov.update(range(int(p[19]), int(p[20]) + 1))  # env_from..env_to
    return cov


def fisher(a, b, c, d, alt="greater"):
    """Fisher exact on [[a,b],[c,d]] with OR; alt='greater' (one-sided, the
    a-priori arms-race direction) or 'two-sided' (reported as primary)."""
    from scipy.stats import fisher_exact
    orr, p = fisher_exact([[a, b], [c, d]], alternative=alt)
    return orr, p


def _valid(t):
    """A 2x2 [[a,b],[c,d]] with no empty margin (else OR undefined)."""
    return ((t[0][0] + t[0][1]) > 0 and (t[1][0] + t[1][1]) > 0
            and (t[0][0] + t[1][0]) > 0 and (t[0][1] + t[1][1]) > 0)


def cmh(tables):
    """Cochran-Mantel-Haenszel across a list of 2x2 [[a,b],[c,d]] tables.
    NB: CMH removes *between*-clade confounding only; it still assumes the
    columns within a clade are independent, which they are not (adjacent LRR
    residues are autocorrelated). Treat the pooled p as anticonservative and
    lead inference with the clade-level test below."""
    import numpy as np
    from statsmodels.stats.contingency_tables import StratifiedTable
    valid = [t for t in tables if _valid(t)]
    if len(valid) < 1:
        return None, None
    arr = np.array([[[t[0][0], t[0][1]], [t[1][0], t[1][1]]] for t in valid])
    st = StratifiedTable(arr.transpose(1, 2, 0))
    orr = st.oddsratio_pooled
    p = st.test_null_odds().pvalue
    return orr, p


def loo_cmh_or(tables):
    """Leave-one-clade-out pooled CMH OR range: shows no single clade drives it."""
    valid = [t for t in tables if _valid(t)]
    if len(valid) < 3:
        return None, None
    ors = []
    for i in range(len(valid)):
        o, _ = cmh(valid[:i] + valid[i + 1:])
        if o is not None:
            ors.append(o)
    return (min(ors), max(ors)) if ors else (None, None)


def haldane_logor(t):
    """log OR with Haldane-Anscombe +0.5 continuity correction, so clades with a
    zero cell (0/inf raw OR) still yield a finite value for the clade-level test
    instead of being silently dropped (which would bias the sign upward)."""
    (a, b), (c, d) = t
    return math.log(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)))


def clade_level_test(tables):
    """Clade as the unit of replication (N = valid clades, not codon columns):
    Wilcoxon signed-rank + sign test on the Haldane-corrected per-clade log-ORs
    against 0. This is the honest inference under within-clade pseudoreplication."""
    import numpy as np
    from scipy.stats import wilcoxon, binomtest
    logors = [haldane_logor(t) for t in tables if _valid(t)]
    n = len(logors)
    if n < 3:
        return dict(n=n, median_or=None, n_pos=None, sign_p=None, wilcoxon_p=None)
    n_pos = sum(1 for x in logors if x > 0)
    # Wilcoxon signed-rank (two-sided) against a null median log-OR of 0
    try:
        wp = wilcoxon(logors, alternative="two-sided",
                      zero_method="wilcox").pvalue
    except ValueError:
        wp = None
    # exact two-sided sign test
    n_nonzero = sum(1 for x in logors if x != 0)
    sp = binomtest(n_pos, n_nonzero, 0.5, alternative="two-sided").pvalue \
        if n_nonzero else None
    return dict(n=n, median_or=float(np.exp(np.median(logors))),
                n_pos=n_pos, sign_p=sp, wilcoxon_p=wp)


def bh_significant(pvals, ors, alpha=0.05):
    """Count clades significant after Benjamini-Hochberg on the per-clade
    two-sided p (OR>1), plus a binomial enrichment of raw-significant clades."""
    from statsmodels.stats.multitest import multipletests
    from scipy.stats import binomtest
    pairs = [(p, o) for p, o in zip(pvals, ors)
             if p is not None and o is not None and math.isfinite(o)]
    if not pairs:
        return dict(n_valid=0, n_bh=0, n_raw=0, binom_p=None)
    ps = [p for p, _ in pairs]
    rej, _, _, _ = multipletests(ps, alpha=alpha, method="fdr_bh")
    n_bh = sum(1 for r, (p, o) in zip(rej, pairs) if r and o > 1)
    n_raw = sum(1 for p, o in pairs if p < alpha and o > 1)
    n_valid = len(pairs)
    binom_p = binomtest(n_raw, n_valid, alpha, alternative="greater").pvalue
    return dict(n_valid=n_valid, n_bh=n_bh, n_raw=n_raw, binom_p=binom_p)


def fmt_p(p):
    """Never print a literal 0.0 p-value: a CMH/Fisher p that underflows
    double precision is reported as the smallest representable bound, not zero."""
    if p is None:
        return "NA"
    if p <= 0.0:
        return "<2.2e-308"
    return f"{p:.2g}"


def fmt_or(o):
    if o is None:
        return "NA"
    if not math.isfinite(o):
        return "inf"
    return f"{o:.3f}"


def process_clade(clade, reps, sel_by_clade, call, sasa_thr, plddt_thr):
    rep = reps[clade]
    rep_tip, species, gene = rep["rep_tip"], rep["species"], rep["gene"]
    cdir = SELDIR / clade
    codon = read_fasta(cdir / f"{clade}.codon.fasta")
    pep = read_fasta(cdir / f"{clade}.pep.faa")
    if rep_tip not in codon or rep_tip not in pep:
        return None, f"{clade}: rep {rep_tip} missing from codon/pep"
    # leading underscore excludes the "*_unrelaxed_rank_001*" companion file
    pdbs = sorted(glob.glob(str(AFDIR / clade / "*_relaxed_rank_001*.pdb")))
    if not pdbs:
        return None, f"{clade}: no folded PDB yet"
    resmap = parse_pdb(pdbs[0])
    colmap = trimmedcol_to_residue(pep[rep_tip], codon[rep_tip])
    nb_end = nbarc_end(species, gene)
    if nb_end is None:
        return None, f"{clade}: no NB-ARC domtbl hit for {gene}"
    lrr_cov = lrr_hit_span(species, gene)

    sel = sel_by_clade.get(clade, {})  # aln_site -> row
    rows, tallies = [], []
    n_tested = len(codon[rep_tip]) // 3
    for col in range(n_tested):
        resnum = colmap[col]
        if resnum is None or resnum not in resmap:
            continue
        resname, plddt, rsasa = resmap[resnum]
        if rsasa is None or plddt < plddt_thr:
            continue
        aln_site = col + 1
        srow = sel.get(aln_site)
        if call == "concordant":
            is_sel = bool(srow and int(srow["concordant"]))
        else:
            is_sel = bool(srow)  # any MEME|FUBAR row present
        in_lrr = resnum > nb_end
        exposed = rsasa >= sasa_thr
        lrr_surface = in_lrr and exposed
        rows.append(dict(
            clade=clade, aln_site=aln_site, rep_residue=resnum, resname=resname,
            plddt=round(plddt, 1), rsasa=round(rsasa, 3),
            in_lrr=int(in_lrr), exposed=int(exposed), lrr_surface=int(lrr_surface),
            in_pfam_lrr=int(resnum in lrr_cov),
            selected=int(is_sel),
            meme_sel=int(srow["meme_sel"]) if srow else 0,
            fubar_sel=int(srow["fubar_sel"]) if srow else 0,
            concordant=int(srow["concordant"]) if srow else 0))
        tallies.append((is_sel, in_lrr, exposed, lrr_surface))
    return dict(rep=rep, nb_end=nb_end, rows=rows, tallies=tallies,
                lrr_cov=len(lrr_cov)), None


def counts_2x2(tallies, colkey):
    """[[sel&col, sel&~col],[~sel&col, ~sel&~col]] for a boolean column selector."""
    a = b = c = d = 0
    for is_sel, in_lrr, exposed, lrr_surf in tallies:
        col = colkey(in_lrr, exposed, lrr_surf)
        if is_sel and col: a += 1
        elif is_sel and not col: b += 1
        elif not is_sel and col: c += 1
        else: d += 1
    return [[a, b], [c, d]]


def main():
    ap = argparse.ArgumentParser(description="Map selected NLR codons to LRR surface")
    ap.add_argument("--call", choices=["either", "concordant"], default="either",
                    help="a site is 'selected' if MEME|FUBAR (either) or MEME&FUBAR "
                         "(concordant); default either")
    ap.add_argument("--sasa", type=float, default=0.20,
                    help="relative-SASA threshold for a solvent-exposed residue "
                         "(default 0.20, the conventional exposed/buried cut)")
    ap.add_argument("--plddt", type=float, default=70.0,
                    help="minimum pLDDT to place a residue on the model (default 70)")
    a = ap.parse_args()

    reps = {r["clade"]: r for r in csv.DictReader(open(REPS), delimiter="\t")}
    sel_by_clade = defaultdict(dict)
    for r in csv.DictReader(open(SITES), delimiter="\t"):
        sel_by_clade[r["clade"]][int(r["aln_site"])] = r

    all_rows, per_clade, skipped = [], [], []
    T = {"T1": (lambda l, e, s: l),          # in LRR region
         "T2": (lambda l, e, s: e),          # exposed (restricted to LRR below)
         "T3": (lambda l, e, s: s)}          # LRR-exposed surface
    strata = {"T1": [], "T2": [], "T3": []}

    for clade in sorted(reps):
        res, err = process_clade(clade, reps, sel_by_clade, a.call, a.sasa, a.plddt)
        if err:
            skipped.append(err)
            continue
        all_rows.extend(res["rows"])
        tallies = res["tallies"]
        lrr_only = [(s, l, e, su) for (s, l, e, su) in tallies if l]  # within LRR
        t1 = counts_2x2(tallies, T["T1"])
        t2 = counts_2x2(lrr_only, T["T2"])
        t3 = counts_2x2(tallies, T["T3"])
        strata["T1"].append(t1); strata["T2"].append(t2); strata["T3"].append(t3)
        or1, p1 = fisher(*t1[0], *t1[1])                      # one-sided (greater)
        or2, p2 = fisher(*t2[0], *t2[1])
        or3, p3 = fisher(*t3[0], *t3[1])
        _, p1t = fisher(*t1[0], *t1[1], alt="two-sided")      # two-sided (primary)
        _, p2t = fisher(*t2[0], *t2[1], alt="two-sided")
        _, p3t = fisher(*t3[0], *t3[1], alt="two-sided")
        per_clade.append(dict(
            clade=clade, rep=res["rep"]["rep_tip"], nb_arc_end=res["nb_end"],
            n_mapped=len(tallies), n_selected=sum(1 for t in tallies if t[0]),
            n_lrr=sum(1 for t in tallies if t[1]),
            n_lrr_surface=sum(1 for t in tallies if t[3]),
            pfam_lrr_res=res["lrr_cov"],
            T1_or=round(or1, 3), T1_p=round(p1, 5), T1_p2=round(p1t, 5),
            T2_or=round(or2, 3), T2_p=round(p2, 5), T2_p2=round(p2t, 5),
            T3_or=round(or3, 3), T3_p=round(p3, 5), T3_p2=round(p3t, 5)))

    # aggregate: pooled counts + CMH (effect size) + clade-level test (honest
    # inference, unit = clade) + BH-corrected per-clade significance + LOO range.
    agg = {}
    for tk in ("T1", "T2", "T3"):
        pooled = [[sum(t[0][0] for t in strata[tk]), sum(t[0][1] for t in strata[tk])],
                  [sum(t[1][0] for t in strata[tk]), sum(t[1][1] for t in strata[tk])]]
        por, pp = fisher(*pooled[0], *pooled[1], alt="two-sided")   # two-sided primary
        cor, cp = cmh(strata[tk])
        cl = clade_level_test(strata[tk])
        loo_lo, loo_hi = loo_cmh_or(strata[tk])
        bh = bh_significant([r[f"{tk}_p2"] for r in per_clade],
                            [r[f"{tk}_or"] for r in per_clade])
        agg[tk] = dict(pooled=pooled, pooled_or=por, pooled_p=pp,
                       cmh_or=cor, cmh_p=cp, clade=cl, loo=(loo_lo, loo_hi), bh=bh)

    SELDIR.mkdir(parents=True, exist_ok=True)
    with open(SITES_OUT, "w", newline="") as fh:
        cols = ["clade", "aln_site", "rep_residue", "resname", "plddt", "rsasa",
                "in_lrr", "exposed", "lrr_surface", "in_pfam_lrr", "selected",
                "meme_sel", "fubar_sel", "concordant"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(all_rows)
    with open(ENRICH_OUT, "w", newline="") as fh:
        cols = ["clade", "rep", "nb_arc_end", "n_mapped", "n_selected", "n_lrr",
                "n_lrr_surface", "pfam_lrr_res",
                "T1_or", "T1_p", "T1_p2", "T2_or", "T2_p", "T2_p2",
                "T3_or", "T3_p", "T3_p2"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(per_clade)
        fh.write(f"# call={a.call}  sasa>={a.sasa}  plddt>={a.plddt}\n")
        fh.write("# T*_p = one-sided (greater, a-priori arms-race direction); "
                 "T*_p2 = two-sided (primary). CMH_p is anticonservative "
                 "(within-clade pseudoreplication); lead with clade-level test.\n")
        for tk in ("T1", "T2", "T3"):
            g = agg[tk]; cl = g["clade"]; bh = g["bh"]; lo, hi = g["loo"]
            loo = f"[{lo:.2f},{hi:.2f}]" if lo is not None else "NA"
            fh.write(
                f"# AGGREGATE {tk}: pooled {g['pooled']} "
                f"pooled_OR={g['pooled_or']:.3f} pooled_p2={fmt_p(g['pooled_p'])} "
                f"CMH_OR={fmt_or(g['cmh_or'])} CMH_p={fmt_p(g['cmh_p'])} "
                f"LOO_CMH_OR={loo} | CLADE-LEVEL(n={cl['n']}): "
                f"median_OR={fmt_or(cl['median_or'])} pos={cl['n_pos']}/{cl['n']} "
                f"signed_rank_p={fmt_p(cl['wilcoxon_p'])} sign_p={fmt_p(cl['sign_p'])} "
                f"| per-clade sig: raw={bh['n_raw']}/{bh['n_valid']} "
                f"BH={bh['n_bh']}/{bh['n_valid']} binom_enrich_p={fmt_p(bh['binom_p'])}\n")

    make_figure(per_clade, agg, all_rows, reps, a)

    print(f"clades processed={len(per_clade)}  skipped={len(skipped)}")
    for s in skipped[:8]:
        print("  skip:", s)
    if per_clade:
        print(f"mapped tested columns={len(all_rows)}  "
              f"selected={sum(r['selected'] for r in all_rows)}")
        for tk, name in (("T1", "LRR-region"), ("T2", "within-LRR exposed"),
                         ("T3", "LRR-surface")):
            g = agg[tk]; cl = g["clade"]; bh = g["bh"]
            print(f"  {tk} {name:20s} CMH OR={fmt_or(g['cmh_or'])} | "
                  f"clade-level (n={cl['n']}): median OR={fmt_or(cl['median_or'])}, "
                  f"signed-rank p={fmt_p(cl['wilcoxon_p'])}, "
                  f"pos={cl['n_pos']}/{cl['n']} | sig clades raw={bh['n_raw']} "
                  f"BH={bh['n_bh']} (binom p={fmt_p(bh['binom_p'])})")
    print(f"wrote {SITES_OUT}\nwrote {ENRICH_OUT}\nwrote {FIG}.pdf/.png")


def make_figure(per_clade, agg, all_rows, reps, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import numpy as np
    style = ROOT / "config" / "eggplant_pub.mplstyle"
    if style.exists():
        plt.style.use(str(style))
    if not per_clade:
        return
    SURF, BURIED, NONLRR = "#D55E00", "#E69F00", "#0072B2"
    MEDIAN_C, CMH_C = "#000000", "#009E73"
    # pick the clade with the most selected sites for the architecture panel
    demo = max(per_clade, key=lambda r: r["n_selected"])
    demo_rows = [r for r in all_rows if r["clade"] == demo["clade"]]
    fig, (axA, axB) = plt.subplots(2, 1, figsize=(6.6, 5.0),
                                   gridspec_kw={"height_ratios": [1, 1.7]})

    # Panel A: linear architecture of the demo rep with selected sites
    rep = reps[demo["clade"]]
    L = int(rep["aa_len"])
    nb_end = demo["nb_arc_end"]
    axA.axhspan(0, 1, xmin=0, xmax=nb_end / L, color="#BBBBBB", alpha=0.5)
    axA.axhspan(0, 1, xmin=nb_end / L, xmax=1.0, color="#7A5195", alpha=0.30)
    axA.text(nb_end / 2, 1.28, "NB-ARC + N-term", ha="center", fontsize=6)
    axA.text((nb_end + L) / 2, 1.28, "LRR region", ha="center", fontsize=6)
    for r in demo_rows:
        if not r["selected"]:
            continue
        x = r["rep_residue"]
        col = SURF if r["lrr_surface"] else (BURIED if r["in_lrr"] else NONLRR)
        axA.plot([x, x], [0, 1], color=col, lw=0.7, alpha=0.9)
    axA.set_xlim(0, L); axA.set_ylim(0, 1.7); axA.set_yticks([])
    axA.set_xlabel(f"residue position ({demo['clade']} representative, {L} aa)")
    axA.set_title(f"A  diversifying-selection codons on the receptor "
                  f"({demo['clade']}, the most-selected clade)",
                  loc="left", fontweight="bold", fontsize=7)
    axA.legend(handles=[Line2D([0], [0], color=SURF, lw=1.4, label="LRR-exposed surface"),
                        Line2D([0], [0], color=BURIED, lw=1.4, label="LRR-buried"),
                        Line2D([0], [0], color=NONLRR, lw=1.4, label="outside LRR")],
               frameon=False, fontsize=5.5, ncol=3, loc="upper center",
               bbox_to_anchor=(0.5, -0.42), handlelength=1.4, columnspacing=1.2)

    # Panel B: per-clade T3 odds ratios, ranked (unit of inference = clade).
    # Filled = individually BH-significant (two-sided Fisher, OR>1); open = not.
    from statsmodels.stats.multitest import multipletests
    pc = [r for r in per_clade
          if r["T3_or"] is not None and np.isfinite(r["T3_or"]) and r["T3_or"] > 0]
    pc = sorted(pc, key=lambda r: r["T3_or"])
    pairs = [(r["T3_p2"], r["T3_or"]) for r in pc]
    finite = [i for i, (p, o) in enumerate(pairs)
              if p is not None and o is not None and np.isfinite(o)]
    bh_flag = {i: False for i in range(len(pc))}
    if finite:
        rej, _, _, _ = multipletests([pairs[i][0] for i in finite],
                                     alpha=0.05, method="fdr_bh")
        for i, r in zip(finite, rej):
            bh_flag[i] = bool(r) and pairs[i][1] > 1
    y = list(range(len(pc)))
    xs = [r["T3_or"] for r in pc]
    sig = [i for i in y if bh_flag[i]]
    nsig = [i for i in y if not bh_flag[i]]
    axB.scatter([xs[i] for i in nsig], nsig, s=14, facecolors="none",
                edgecolors=SURF, linewidths=0.6, label="per-clade OR (n.s.)")
    axB.scatter([xs[i] for i in sig], sig, s=16, color=SURF,
                label="per-clade OR (BH-significant)")
    axB.axvline(1.0, color="k", lw=0.6, ls=":")
    g = agg["T3"]; cl = g["clade"]
    if cl["median_or"]:
        axB.axvline(cl["median_or"], color=MEDIAN_C, lw=1.1,
                    label=f"median per-clade OR = {cl['median_or']:.2f}")
    if g["cmh_or"]:
        axB.axvline(g["cmh_or"], color=CMH_C, lw=1.1, ls="--",
                    label=f"CMH pooled OR = {g['cmh_or']:.2f}")
    axB.set_ylim(-1, len(pc)); axB.set_yticks([])
    axB.set_ylabel(f"{len(pc)} NLR clades, ranked by OR")
    axB.set_xscale("log")
    axB.set_xlabel("odds ratio: diversifying-selection enrichment on the "
                   "LRR-exposed surface (T3, log scale)")
    axB.set_title("B  per-clade LRR-surface enrichment "
                  "(clade as the unit of inference)",
                  loc="left", fontweight="bold", fontsize=7)
    # honest clade-level stat, in-panel (no underflowing pooled p)
    stat = (f"Wilcoxon signed-rank p = {fmt_p(cl['wilcoxon_p'])}\n"
            f"{cl['n_pos']}/{cl['n']} clades OR > 1  |  "
            f"{g['bh']['n_bh']}/{g['bh']['n_valid']} BH-significant")
    axB.text(0.03, 0.03, stat, transform=axB.transAxes, fontsize=5.8,
             va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7", lw=0.5))
    axB.legend(frameon=False, fontsize=5.5, loc="upper left",
               handlelength=1.4)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}.{ext}", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
