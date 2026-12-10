"""Shared sollyc4.0_ID label handling for the label-audit chain (fix of 2026-12-07).

Bug fixed: a sollyc4.0_ID value can list several tomato identifiers ("Solyc07g062510.2, Solyc07g062520")
and identifiers can carry two-level version suffixes (".5.1"). The old code compared the whole string,
after removing only one ".N", with the syntenic partner, so multi-identifier genes could never be
CONCORDANT and version-suffixed single identifiers mismatched.

Rules used everywhere downstream:
  identifiers(g)      label split on ",", every trailing version suffix stripped
  partners(g)         set of tomato genes collinear with g (MCScanX, version-stripped)
  class(g)            CONCORDANT if identifiers(g) & partners(g); DISCORDANT if partners but no overlap;
                      UNRESOLVED if no partners
  group(X)            genes carrying identifier X (a multi-identifier gene is in every group it names)
  syntenic copy of X  gene in group(X) whose partners contain X
  ref identifier(g)   the matched (syntenic) identifier if any, else the first listed identifier
For single-identifier genes these rules are identical to the original pipeline.
"""
import re, collections

def strip_all(s):
    return re.sub(r"(\.\d+)+$", "", s.strip())

def ids_of(raw):
    return [strip_all(x) for x in raw.split(",") if x.strip()]

def gff_labels(gff):
    """gene -> dict(ids=[...], pfam=set) for genes carrying a sollyc4.0_ID."""
    out = {}
    for line in open(gff):
        if "\tgene\t" not in line:
            continue
        a = line.split("\t")[8]
        g = re.search(r"ID=gene:([^;]+)", a); lab = re.search(r"sollyc4\.0_ID=([^;\n]+)", a)
        if g and lab:
            out[g.group(1)] = dict(ids=ids_of(lab.group(1)),
                                   pfam=set(re.findall(r"Pfam:(PF\d+)", a)))
    return out

def partners_from_collinearity(path, gene_prefix_test, code=None):
    """gene -> set(tomato gene) over cross (genome<->sl) MCScanX blocks.
    gene_prefix_test(id) -> True for genes of the focal genome; code = 2-letter chromosome prefix of the
    focal genome in block headers (None = accept any non-sl&sl pair)."""
    syn = collections.defaultdict(set); cross = False
    for line in open(path):
        m = re.match(r"## Alignment \d+:.* (\w+)&(\w+)", line)
        if m:
            a, b = m.group(1), m.group(2)
            if code is None:
                cross = (a.startswith("sl")) != (b.startswith("sl"))
            else:
                cross = (a.startswith(code) and b.startswith("sl")) or (b.startswith(code) and a.startswith("sl"))
            continue
        if not cross:
            continue
        am = re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)", line)
        if not am:
            continue
        g1, g2 = am.group(1), am.group(2)
        foc = g1 if gene_prefix_test(g1) else (g2 if gene_prefix_test(g2) else None)
        sl = g1 if g1.startswith("Solyc") else (g2 if g2.startswith("Solyc") else None)
        if foc and sl:
            syn[foc].add(strip_all(sl))
    return syn

def gene_class(ids, partners):
    if not partners:
        return "UNRESOLVED"
    return "CONCORDANT" if set(ids) & partners else "DISCORDANT"

def groups(labels):
    """identifier -> [genes]; labels: gene -> dict(ids=...)."""
    out = collections.defaultdict(list)
    for g, d in labels.items():
        for i in d["ids"]:
            out[i].append(g)
    return out

def syntenic_copies(ident, genes, partners):
    return [g for g in genes if ident in partners.get(g, ())]

def ref_identifier(ids, partners):
    hit = sorted(set(ids) & (partners or set()))
    return hit[0] if hit else ids[0]
