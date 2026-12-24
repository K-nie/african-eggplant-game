#!/usr/bin/env python3
"""Longest-isoform proteome per gene (ties: first seen). Headers rewritten to the gene ID.
Usage: 01_longest_isoforms.py <in.faa> <out.faa> <aeth|tomato>"""
import sys, re
inp, out, kind = sys.argv[1:4]
seqs = {}; order = []; name = None; buf = []
def flush():
    if name is None: return
    s = "".join(buf).rstrip("*")
    if kind == "tomato":
        gene = re.sub(r"\.\d+\.\d+$", "", name.split()[0])
        tx = name.split()[0]
    else:
        m = re.search(r"gene=gene:(\S+)", name); gene = m.group(1)
        tx = name.split()[0].replace("mRNA:", "")
    if gene not in seqs: order.append(gene)
    if gene not in seqs or len(s) > len(seqs[gene][1]): seqs[gene] = (tx, s)
for line in open(inp):
    if line.startswith(">"):
        flush(); name = line[1:].strip(); buf = []
    else: buf.append(line.strip())
flush()
with open(out, "w") as fh:
    for g in order:
        tx, s = seqs[g]; fh.write(f">{g} {tx}\n{s}\n")
print(f"{inp}: {len(order)} genes written to {out}", file=sys.stderr)
