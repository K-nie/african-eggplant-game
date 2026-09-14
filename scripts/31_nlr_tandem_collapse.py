#!/usr/bin/env python
"""Collapse NLR tandem arrays into independent loci, then re-test torvum's
private-NLR enrichment so it is not inflated by pseudoreplication.

NLRs cluster physically: a burst of tandem duplication yields many paralogs at
one locus that share one evolutionary origin, so counting each copy as an
independent 'private' observation double-counts a single event. Before trusting
the per-gene enrichment (torvum NLR-private ratio 1.36, Fisher p=8e-3) we join
each NLR gene to its GFF coordinate, cluster same-chromosome NLRs into arrays
(two adjacency rules -- <=8 intervening genes, the Meyers/Jupe NLR-cluster
standard, and a 200 kb physical gap -- reported side by side), collapse each
array to one locus, and re-run the census and Fisher test at locus level. A
private locus is one whose every NLR member is lineage-private. The genome-wide
private background is left at per-gene resolution, which makes the locus-level
test conservative (harder to reach significance): if torvum's enrichment holds
after collapse, pseudoreplication is not driving it.
"""
from pathlib import Path
import csv, glob, re
from scipy.stats import fisher_exact

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
OF = Path(sorted(glob.glob(str(ROOT / "data/orthofinder_out/Results_*")))[-1])
NLR = ROOT / "results/cluster_pull/nlr/out/nlr_genes.tsv"
TAB = ROOT / "results/tables"
SRC = ROOT / "results/source_data"

SPP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
GFF = {"aethiopicum": "aethiopicum/Saethiopicum_genes.gff3",
       "anguivi": "anguivi/Sanguivi_genes.gff3",
       "macrocarpon": "macrocarpon/Smacrocarpon_genes.gff3",
       "torvum": "torvum/Storvum_genes.gff3"}
MAX_INTERVENING = 8            # Meyers/Jupe NLR-cluster rule (<=8 non-NLR genes)
MAX_GAP_BP = 200_000          # physical-proximity rule

# ---------- gene -> occupancy class (core/shared/private) ----------
gene2cls = {}
with open(OF / "Orthogroups/Orthogroups.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        present = [sp for sp in SPP if (row[sp] or "").strip()]
        cls = "core" if len(present) == 4 else ("private" if len(present) == 1 else "shared")
        for sp in SPP:
            for g in (row[sp] or "").split(","):
                g = g.strip()
                if g:
                    gene2cls[g] = cls

# ---------- NLR genes per species ----------
nlr = {sp: set() for sp in SPP}
for r in csv.DictReader(open(NLR), delimiter="\t"):
    nlr[r["species"]].add(r["gene"])

# ---------- genome-wide per-gene private background (for conservative Fisher) ----------
gpriv = {sp: 0 for sp in SPP}
gtot = {sp: 0 for sp in SPP}
with open(OF / "Orthogroups/Orthogroups.GeneCount.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        cnt = {sp: int(row[sp]) for sp in SPP}
        priv = sum(1 for sp in SPP if cnt[sp] > 0) == 1
        for sp in SPP:
            gtot[sp] += cnt[sp]
            if priv:
                gpriv[sp] += cnt[sp]
with open(OF / "Orthogroups/Orthogroups_UnassignedGenes.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        for sp in SPP:
            if (row[sp] or "").strip():
                gpriv[sp] += 1
                gtot[sp] += 1


def base_gene(gid):
    return gid.rsplit(".", 1)[0]          # Soltor1_01g000170.1 -> Soltor1_01g000170


def parse_gff_rank(path):
    """Return {gene_id: (chrom, start, rank_on_chrom)} using gene features."""
    rows = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            m = re.search(r"ID=gene:([^;]+)", f[8])
            if not m:
                continue
            rows.append((f[0], int(f[3]), m.group(1)))
    rank = {}
    by_chrom = {}
    for chrom, start, gid in rows:
        by_chrom.setdefault(chrom, []).append((start, gid))
    for chrom, lst in by_chrom.items():
        lst.sort()
        for i, (start, gid) in enumerate(lst):
            rank[gid] = (chrom, start, i)
    return rank


def cluster(members, rule):
    """members: list of (chrom, start, rank, gene, cls). Single-linkage per chrom.
    rule='rank' (<=MAX_INTERVENING between adjacent NLRs) or 'bp' (<=MAX_GAP_BP)."""
    arrays = []
    by_chrom = {}
    for m in members:
        by_chrom.setdefault(m[0], []).append(m)
    for chrom, lst in by_chrom.items():
        lst.sort(key=lambda x: x[2] if rule == "rank" else x[1])
        cur = [lst[0]]
        for prev, m in zip(lst, lst[1:]):
            if rule == "rank":
                close = (m[2] - prev[2] - 1) <= MAX_INTERVENING
            else:
                close = (m[1] - prev[1]) <= MAX_GAP_BP
            if close:
                cur.append(m)
            else:
                arrays.append(cur); cur = [m]
        arrays.append(cur)
    return arrays


def locus_stats(sp, rule):
    # map NLRs to coords; genes absent from GFF are treated as unplaced singletons
    rank = RANK[sp]
    placed, unplaced = [], 0
    for g in nlr[sp]:
        bg = base_gene(g)
        if bg in rank:
            chrom, start, rk = rank[bg]
            placed.append((chrom, start, rk, g, gene2cls.get(g, "private")))
        else:
            unplaced += 1                 # unassigned singleton, its own locus
    arrays = cluster(placed, rule)
    n_genes = len(placed) + unplaced
    n_loci = len(arrays) + unplaced
    priv_genes = sum(1 for m in placed if m[4] == "private") + unplaced
    # a locus is private iff every NLR member is private
    priv_loci = sum(1 for a in arrays if all(m[4] == "private" for m in a)) + unplaced
    in_array = sum(len(a) for a in arrays if len(a) > 1)
    max_arr = max((len(a) for a in arrays), default=0)
    return dict(n_genes=n_genes, n_loci=n_loci, priv_genes=priv_genes,
                priv_loci=priv_loci, in_array=in_array, max_arr=max_arr,
                unplaced=unplaced)


RANK = {sp: parse_gff_rank(ROOT / "data/genomes" / GFF[sp]) for sp in SPP}

TAB.mkdir(exist_ok=True); SRC.mkdir(exist_ok=True)
for rule, tag in (("rank", "<=8 intervening genes"), ("bp", "<=200 kb gap")):
    print(f"\n===== tandem rule: {tag} =====")
    hdr = ["species", "nlr_genes", "nlr_loci", "pct_in_arrays", "max_array",
           "priv_genes", "priv_loci", "gene_priv_pct", "locus_priv_pct",
           "locus_ratio_vs_genome", "fisher_p_locus"]
    rows = []
    print(f"{'species':12} {'genes':>5} {'loci':>5} {'%arr':>5} {'max':>4} "
          f"{'pGene':>6} {'pLoci':>6} {'gPr%':>6} {'lPr%':>6} {'ratio':>6} {'Fisher_p':>9}")
    for sp in SPP:
        d = locus_stats(sp, rule)
        gene_pp = 100 * d["priv_genes"] / d["n_genes"]
        loc_pp = 100 * d["priv_loci"] / d["n_loci"]
        base_pp = 100 * gpriv[sp] / gtot[sp]
        ratio = loc_pp / base_pp
        _, fp = fisher_exact([[d["priv_loci"], d["n_loci"] - d["priv_loci"]],
                             [gpriv[sp], gtot[sp] - gpriv[sp]]], alternative="greater")
        pct_arr = 100 * d["in_array"] / d["n_genes"]
        rows.append([sp, d["n_genes"], d["n_loci"], f"{pct_arr:.1f}", d["max_arr"],
                     d["priv_genes"], d["priv_loci"], f"{gene_pp:.2f}", f"{loc_pp:.2f}",
                     f"{ratio:.2f}", f"{fp:.2e}"])
        print(f"{sp:12} {d['n_genes']:5} {d['n_loci']:5} {pct_arr:5.1f} {d['max_arr']:4} "
              f"{d['priv_genes']:6} {d['priv_loci']:6} {gene_pp:6.2f} {loc_pp:6.2f} "
              f"{ratio:6.2f} {fp:9.2e}")
    suffix = "rank8" if rule == "rank" else "bp200k"
    for dest in (TAB / f"Table11_NLR_tandem_collapse_{suffix}.tsv",
                 SRC / f"Fig12_nlr_tandem_{suffix}.csv"):
        delim = "," if dest.suffix == ".csv" else "\t"
        with open(dest, "w", newline="") as fh:
            w = csv.writer(fh, delimiter=delim)
            w.writerow(hdr); w.writerows(rows)
print("\nwrote Table11_NLR_tandem_collapse_{rank8,bp200k}.tsv + source_data")
