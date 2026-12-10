#!/usr/bin/env python3
"""Job 2 (2026-12-07): gene-structure departure for every ortholog-block mismatch pair in S27.

Rule (pg_build_s27.py): intron count = number of CDS records - 1; for S. aethiopicum the primary count uses the longest isoform, the sensitivity count groups by mRNA id
with one '.N' suffix removed, i.e. summed over all isoforms; tomato: the labelled gene. A copy DEPARTS
the tomato structure when the tomato gene has >=1 intron and the copy has 0 introns or fewer than half the tomato
count. structure_departs = both / syn / best / neither; NA when tomato has no CDS model; a copy with no CDS model
counts as not departing. Groups: recent (Ks between copies < 0.21), older (>= 0.21), undated (Ks NA).
Test: exact two-sided binomial test of syn-only vs best-only departures (H0: either copy equally likely).
From 2026-12-07 S27 carries the longest-isoform rule as structure_departs (primary) and the summed rule as
structure_departs_summed (sensitivity); both are read from the file. For the published S27 (summed rule only) the
longest-isoform count is recomputed here (2,729 S. aethiopicum genes have >1 isoform).
Usage: pg_structure_departs.py <S27_Dataset.tsv> [label]"""
import sys, re, csv, collections, pathlib
from scipy.stats import binomtest
ROOT = pathlib.Path(__file__).resolve().parents[2]
S27 = sys.argv[1]; LABEL = sys.argv[2] if len(sys.argv) > 2 else S27
rows = [l for l in open(S27) if not l.startswith("#")]
d = list(csv.DictReader(rows, delimiter="\t"))

# longest-isoform intron counts for the sensitivity
cds_by_mrna = collections.Counter(); mrna_gene = {}; mrna_len = collections.Counter()
for line in open(ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "CDS": continue
    m = re.search(r"Parent=mRNA:([^;\s]+)", f[8])
    if not m: continue
    mid = m.group(1); cds_by_mrna[mid] += 1; mrna_len[mid] += int(f[4]) - int(f[3]) + 1
    mrna_gene[mid] = re.sub(r"\.\d+$", "", mid)
longest = {}
for mid, g in mrna_gene.items():
    if g not in longest or mrna_len[mid] > mrna_len[longest[g]]: longest[g] = mid
n_iso = collections.Counter(mrna_gene.values())
def introns_longest(g): return cds_by_mrna[longest[g]] - 1 if g in longest else None

def grp(r):
    k = r["Ks_between_copies"]
    return "undated" if k in ("NA", "") else ("recent" if float(k) < 0.21 else "older")
def departs(i, it): return it > 0 and i is not None and (i == 0 or i < it / 2)
def dep_sens(r):
    it = r["introns_tomato"]
    if it == "NA": return "NA"
    it = int(it); b = departs(introns_longest(r["best_hit_copy"]), it); s = departs(introns_longest(r["syntenic_copy"]), it)
    return "both" if (s and b) else ("syn" if s else ("best" if b else "neither"))

def table(key):
    out = []
    for g in ("all", "recent", "older", "undated"):
        sub = [r for r in d if g == "all" or grp(r) == g]
        c = collections.Counter(key(r) for r in sub)
        syn, best = c.get("syn", 0), c.get("best", 0)
        p = binomtest(syn, syn + best, 0.5).pvalue if syn + best else float("nan")
        out.append((g, len(sub), syn, best, c.get("both", 0), c.get("neither", 0), c.get("NA", 0), p))
    return out

print(f"# {LABEL}: {len(d)} ortholog-block mismatch pairs")
multi = sum(1 for r in d if n_iso[r["best_hit_copy"]] > 1 or n_iso[r["syntenic_copy"]] > 1)
print(f"# pairs where either copy has >1 isoform: {multi}")
if "structure_departs_summed" in d[0]:     # S27 built with the longest-isoform primary rule (2026-12-07)
    RULES = (("primary: longest isoform (S27 structure_departs)", lambda r: r["structure_departs"]),
             ("sensitivity: summed over isoforms (S27 structure_departs_summed)", lambda r: r["structure_departs_summed"]))
else:                                       # S27 as published (summed rule); longest isoform recomputed here
    RULES = (("published rule (summed over isoforms)", lambda r: r["structure_departs"]),
             ("sensitivity: longest isoform", dep_sens))
for name, key in RULES:
    print(f"## {name}")
    print("group\tn_pairs\tsyn_only\tbest_only\tboth\tneither\tNA\tbinomial_p_syn_vs_best")
    for g, n, s, b, bo, ne, na, p in table(key):
        print(f"{g}\t{n}\t{s}\t{b}\t{bo}\t{ne}\t{na}\t{p:.3g}")
