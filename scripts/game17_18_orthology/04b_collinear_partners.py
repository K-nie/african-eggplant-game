#!/usr/bin/env python3
"""Tomato genes collinear (existing MCScanX runs) with any eggplant gene in the tree set, plus the 1a top-5
ITAG4.0 hits of GAME17/GAME18; kept if homologous to GAME17 or GAME18 (DIAMOND bitscore >= 100)."""
import re, subprocess, os
R = "results/game17_18_orthology"; T = f"{R}/1c_tree"
ids = {l.split("|")[1].strip() for l in open(f"{T}/ids_set_round1.txt")}
COLL = {"Solaet3": "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity",
        **{p: f"results/phase1b_pangenome/_label_audit_inputs/mcx_{g}/{g}.collinearity" for p, g in (("Solang8", "anguivi"), ("Solmac3", "macrocarpon"), ("Soltor1", "torvum"))}}
cand = set()
for f in COLL.values():
    for l in open(f):
        m = re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)", l)
        if m:
            a, b = m.group(1), m.group(2)
            if a in ids and b.startswith("Solyc"): cand.add(b)
            if b in ids and a.startswith("Solyc"): cand.add(a)
seen = set()
for l in open(f"{R}/1a_ref_check/refs_vs_itag4.tsv"):
    q, s = l.split("\t")[:2]
    if q.startswith(("GAME17", "GAME18")): cand.add(s)
cand -= {i for i in ids if i.startswith("Solyc")}
SK = os.environ["SEQKIT"]; D = os.environ["DIAMOND"]
open(f"{T}/_c.txt", "w").write("\n".join(sorted(cand)) + "\n")
subprocess.run(f"{SK} grep -f {T}/_c.txt {R}/proteomes/tomato.faa > {T}/_c.faa", shell=True, check=True, stderr=subprocess.DEVNULL)
out = subprocess.run(f"{D} blastp --very-sensitive -q {T}/_c.faa -d {R}/proteomes/tomato --max-target-seqs 50 -e 1e-5 --outfmt 6 qseqid sseqid bitscore --quiet",
                     shell=True, capture_output=True, text=True, check=True).stdout
keep = {}
for l in out.splitlines():
    q, s, b = l.split("\t")
    if s in ("Solyc07g043480", "Solyc07g043500"): keep[q] = max(keep.get(q, 0), float(b))
with open(f"{T}/ids_tomato_added_partners.tsv", "w") as fh:
    fh.write("gene\tbest_bitscore_to_GAME17_or_GAME18\tkept\n")
    for c in sorted(cand): fh.write(f"{c}\t{keep.get(c, 'NA')}\t{'yes' if keep.get(c, 0) >= 100 else 'no'}\n")
os.remove(f"{T}/_c.txt"); os.remove(f"{T}/_c.faa")
