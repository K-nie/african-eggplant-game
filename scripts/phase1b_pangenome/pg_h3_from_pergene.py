"""H3 (gene FST outliers, DISCORDANT vs CONCORDANT) from the per-gene FST table, using pg_a5_h3_fst.py's OWN
post-processing code. The VCF streaming step (bcftools +fill-tags, ~4.5 GB) ran once on the cluster and wrote
a5_h3_pergene_fst.tsv (num, den, n_snp per gene); per-gene FST does not depend on the label classes, so every
chain reuses it. This rebuilds the script's in-memory `genes` and `nsnp`, then executes the script's source
from the line after `p.wait()` (threshold, Fisher test, FST column of Table_A5, a5_h3_fst.json) unchanged.
Usage: pg_h3_from_pergene.py <pg_a5_h3_fst.py copy> <a5_h3_pergene_fst.tsv> <cluster a5_h3_fst.json>"""
import sys, json
src = open(sys.argv[1]).read()
head, sep, tail = src.partition("p.wait()\n")
assert sep, "p.wait() marker not found"
pre = head.split("# gene windows per chrom")[0]          # imports + constants (ROOT, GFF, VCF, RES, ...)
genes = {}
for line in open(sys.argv[2]):
    if line.startswith("gene\t"): continue
    g, num, den, ns, _ = line.rstrip("\n").split("\t")
    genes[g] = dict(num=float(num), den=float(den), ns=int(ns))
nsnp = json.load(open(sys.argv[3]))["n_snps_used"]
sys.argv = [sys.argv[1], "unused-groups"]                 # the script reads sys.argv[1] as the groups file
ns_ = {"__name__": "h3"}
exec(compile(pre, "pg_a5_h3_fst.py[pre]", "exec"), ns_)
ns_.update(genes=genes, nsnp=nsnp)
exec(compile(tail, "pg_a5_h3_fst.py[post]", "exec"), ns_)
