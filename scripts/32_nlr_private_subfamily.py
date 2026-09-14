#!/usr/bin/env python
"""Break the lineage-private NLR census down by receptor subfamily (CNL / TNL /
RNL) to ask whether torvum's raw private-gene signal was concentrated in one
class -- and whether it survives tandem-array collapse within a class.

This is descriptive, not a per-subfamily hypothesis test: RNL carries only ~2
genes per species and TNL ~50-57, so a within-class Fisher test would be badly
underpowered (the research plan flags per-subfamily selection as exploratory).
We therefore report counts: for each species x class, the private NLR genes and,
after collapsing tandem arrays (<=8 intervening genes, the same rule as
Table11), the number of independent private loci. If torvum's 61 raw private
genes collapse to a handful of loci spread across classes, the vanished
aggregate enrichment has no subfamily texture worth elevating.
"""
from pathlib import Path
import csv, glob, re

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
MAX_INTERVENING = 8
CLASSES = ["CNL/other", "TNL", "RNL"]


def base_gene(gid):
    return gid.rsplit(".", 1)[0]


# ---------- gene -> occupancy class (core/shared/private) ----------
gene2occ = {}
with open(OF / "Orthogroups/Orthogroups.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        present = [sp for sp in SPP if (row[sp] or "").strip()]
        occ = "private" if len(present) == 1 else ("core" if len(present) == 4 else "shared")
        for sp in SPP:
            for g in (row[sp] or "").split(","):
                g = g.strip()
                if g:
                    gene2occ[g] = occ
# unassigned genes are private singletons
with open(OF / "Orthogroups/Orthogroups_UnassignedGenes.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        for sp in SPP:
            g = (row[sp] or "").strip()
            if g:
                gene2occ[g] = "private"

# ---------- NLR gene -> subfamily ----------
nlr_cls = {sp: {} for sp in SPP}
for r in csv.DictReader(open(NLR), delimiter="\t"):
    nlr_cls[r["species"]][r["gene"]] = r["class"]


def parse_gff_rank(path):
    by_chrom = {}
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            m = re.search(r"ID=gene:([^;]+)", f[8])
            if m:
                by_chrom.setdefault(f[0], []).append((int(f[3]), m.group(1)))
    rank = {}
    for chrom, lst in by_chrom.items():
        lst.sort()
        for i, (start, gid) in enumerate(lst):
            rank[gid] = (chrom, start, i)
    return rank


RANK = {sp: parse_gff_rank(ROOT / "data/genomes" / GFF[sp]) for sp in SPP}


def cluster_rank(members):
    """members: list of (chrom, start, rank, gene). Single-linkage per chrom by
    <=MAX_INTERVENING genes. Returns list of arrays (each a list of members)."""
    arrays = []
    by_chrom = {}
    for m in members:
        by_chrom.setdefault(m[0], []).append(m)
    for chrom, lst in by_chrom.items():
        lst.sort(key=lambda x: x[2])
        cur = [lst[0]]
        for prev, m in zip(lst, lst[1:]):
            if (m[2] - prev[2] - 1) <= MAX_INTERVENING:
                cur.append(m)
            else:
                arrays.append(cur); cur = [m]
        arrays.append(cur)
    return arrays


# For each species, collapse ALL NLRs into loci once, then label a private
# locus by its member subfamilies. A private locus is one whose every member is
# lineage-private; its subfamily is the majority class of its private members.
hdr = ["species", "subfamily", "nlr_genes", "priv_genes", "priv_loci"]
rows = []
print(f"{'species':12} {'class':10} {'nGenes':>6} {'privGene':>8} {'privLoci':>8}")
for sp in SPP:
    rank = RANK[sp]
    placed, unplaced_priv = [], []
    for g, cls in nlr_cls[sp].items():
        bg = base_gene(g)
        if bg in rank:
            chrom, start, rk = rank[bg]
            placed.append((chrom, start, rk, g))
        elif gene2occ.get(g, "private") == "private":
            unplaced_priv.append((g, cls))
    arrays = cluster_rank(placed)
    # per-class tallies
    genes_by_cls = {c: 0 for c in CLASSES}
    priv_genes_by_cls = {c: 0 for c in CLASSES}
    priv_loci_by_cls = {c: 0 for c in CLASSES}
    for g, cls in nlr_cls[sp].items():
        genes_by_cls[cls] = genes_by_cls.get(cls, 0) + 1
        if gene2occ.get(g, "private") == "private":
            priv_genes_by_cls[cls] = priv_genes_by_cls.get(cls, 0) + 1
    for a in arrays:
        priv_members = [(m[3], nlr_cls[sp][m[3]]) for m in a
                        if gene2occ.get(m[3], "private") == "private"]
        if len(priv_members) == len(a):        # locus is fully private
            # assign locus to majority private-member class
            counts = {}
            for _, c in priv_members:
                counts[c] = counts.get(c, 0) + 1
            maj = max(counts, key=counts.get)
            priv_loci_by_cls[maj] = priv_loci_by_cls.get(maj, 0) + 1
    for g, cls in unplaced_priv:              # unplaced private singletons = own locus
        priv_loci_by_cls[cls] = priv_loci_by_cls.get(cls, 0) + 1
    for c in CLASSES:
        rows.append([sp, c, genes_by_cls[c], priv_genes_by_cls[c], priv_loci_by_cls[c]])
        print(f"{sp:12} {c:10} {genes_by_cls[c]:6} {priv_genes_by_cls[c]:8} "
              f"{priv_loci_by_cls[c]:8}")

TAB.mkdir(exist_ok=True); SRC.mkdir(exist_ok=True)
for dest in (TAB / "Table12_NLR_private_subfamily.tsv",
             SRC / "Table12_NLR_private_subfamily.csv"):
    delim = "," if dest.suffix == ".csv" else "\t"
    with open(dest, "w", newline="") as fh:
        w = csv.writer(fh, delimiter=delim)
        w.writerow(hdr); w.writerows(rows)
print("\nwrote Table12_NLR_private_subfamily.tsv + source_data")
