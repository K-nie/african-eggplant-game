#!/usr/bin/env python3
"""Step 1b summary: top 5 hits each way (best HSP per subject) and the reciprocal-best-hit call."""
import csv, collections
R = "results/game17_18_orthology/1b_rbh"
NAME = {"Solyc07g043480": "GAME17", "Solyc07g043500": "GAME18"}
SP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
def load(path):
    hits = collections.defaultdict(list); seen = set()
    for r in csv.reader(open(path), delimiter="\t"):
        q, s = r[0], r[1]
        if (q, s) in seen: continue          # keep the top-scoring HSP per pair
        seen.add((q, s))
        pid, L, ql, sl, qs, qe, ss, se, ev, bs = float(r[2]), int(r[3]), int(r[4]), int(r[5]), int(r[6]), int(r[7]), int(r[8]), int(r[9]), r[10], float(r[11])
        hits[q].append(dict(q=q, s=s, pident=pid, qcov=round(100*(qe-qs+1)/ql, 1), scov=round(100*(se-ss+1)/sl, 1), qlen=ql, slen=sl, evalue=ev, bitscore=bs))
    for q in hits: hits[q].sort(key=lambda h: -h["bitscore"])
    return hits
rev = load(f"{R}/rev_vs_itag4.tsv")
out = open(f"{R}/top5_both_directions.tsv", "w")
out.write("direction\tgene\tspecies\tquery\trank\tsubject\tpident\tqcov\tscov\tbitscore\tevalue\n")
summ = open(f"{R}/rbh_summary.tsv", "w")
summ.write("gene\ttomato_query\tspecies\tbest_fwd_hit\tfwd_pident\tfwd_qcov\tfwd_scov\tfwd_bitscore\tsecond_fwd_hit\tsecond_bitscore\tbest_rev_hit\trev_bitscore\trev_hit_to_query_bitscore\treciprocal_best_hit\n")
for sp in SP:
    fwd = load(f"{R}/fwd_{sp}.tsv")
    for q in NAME:
        hs = fwd.get(q, [])
        for i, h in enumerate(hs[:5], 1):
            out.write(f"forward\t{NAME[q]}\t{sp}\t{q}\t{i}\t{h['s']}\t{h['pident']}\t{h['qcov']}\t{h['scov']}\t{h['bitscore']}\t{h['evalue']}\n")
        if not hs:
            summ.write(f"{NAME[q]}\t{q}\t{sp}\tnone" + "\t" * 9 + "\tno\n"); continue
        b = hs[0]; r = rev.get(b["s"], [])
        for i, h in enumerate(r[:5], 1):
            out.write(f"reverse\t{NAME[q]}\t{sp}\t{b['s']}\t{i}\t{h['s']}\t{h['pident']}\t{h['qcov']}\t{h['scov']}\t{h['bitscore']}\t{h['evalue']}\n")
        back = next((h["bitscore"] for h in r if h["s"] == q), "NA")
        rbh = "yes" if r and r[0]["s"] == q else "no"
        sec = hs[1] if len(hs) > 1 else dict(s="NA", bitscore="NA")
        summ.write(f"{NAME[q]}\t{q}\t{sp}\t{b['s']}\t{b['pident']}\t{b['qcov']}\t{b['scov']}\t{b['bitscore']}\t{sec['s']}\t{sec['bitscore']}\t{r[0]['s'] if r else 'NA'}\t{r[0]['bitscore'] if r else 'NA'}\t{back}\t{rbh}\n")
