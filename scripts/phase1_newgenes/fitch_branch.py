#!/usr/bin/env python3
"""Protein Fitch parsimony on the fixed topology (((aeth,ang),mac),tor).
Counts aeth-branch and mac-branch amino-acid substitutions (positions where the
tip differs from its reconstructed ancestor). Gapped columns skipped. Matches
scripts/88 (GAME7 recount) convention. Input = a 4-taxon protein alignment whose
headers are aethiopicum/anguivi/macrocarpon/torvum (or aeth/ang/mac/tor)."""
import sys
AA = set("ACDEFGHIKLMNPQRSTVWY")

def read_aln(path):
    seqs, name = {}, None
    for ln in open(path):
        if ln.startswith(">"):
            name = ln[1:].strip().split()[0]; seqs[name] = []
        elif name: seqs[name].append(ln.strip())
    out = {k: "".join(v) for k, v in seqs.items()}
    # normalise to short keys
    norm = {}
    for k, v in out.items():
        kl = k.lower()
        for sp in ["aeth","ang","mac","tor"]:
            full = {"aeth":"aethiopicum","ang":"anguivi","mac":"macrocarpon","tor":"torvum"}[sp]
            if kl == sp or kl == full or kl.startswith(sp):
                norm[sp] = v; break
    return norm

def fitch(states, topo):
    up = {}
    def post(n):
        if isinstance(n, str): up[n] = {states[n]}; return up[n]
        s = [post(c) for c in n]; inter = set.intersection(*s)
        up[n] = inter if inter else set.union(*s); return up[n]
    post(topo)
    assign = {}
    def pre(n, ps):
        if isinstance(n, str): assign[n] = states[n]; return
        assign[n] = ps if (ps is not None and ps in up[n]) else sorted(up[n])[0]
        for c in n: pre(c, assign[n])
    pre(topo, None)
    return assign

if __name__ == "__main__":
    aln = read_aln(sys.argv[1])
    for sp in ["aeth","ang","mac","tor"]:
        if sp not in aln: sys.exit(f"missing {sp} in alignment")
    topo = ((("aeth","ang"),"mac"),"tor")
    L = len(aln["aeth"])
    aeth_subs=[]; mac_subs=[]
    for i in range(L):
        col = {l: aln[l][i] for l in ["aeth","ang","mac","tor"]}
        if any(col[l] not in AA for l in col): continue
        a = fitch(col, topo)
        anc_ae = a[("aeth","ang")]                 # ancestor of (aeth,ang)
        anc_in = a[(("aeth","ang"),"mac")]         # ancestor of (aeth,ang,mac)
        if a["aeth"] != anc_ae: aeth_subs.append((i+1, anc_ae, a["aeth"]))
        if a["mac"] != anc_in: mac_subs.append((i+1, anc_in, a["mac"]))
    print(f"aeth-branch substitutions: {len(aeth_subs)}  {['%d%s>%s'%(p,x,y) for p,x,y in aeth_subs]}")
    print(f"mac-branch  substitutions: {len(mac_subs)}  {['%d%s>%s'%(p,x,y) for p,x,y in mac_subs]}")
