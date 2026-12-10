#!/usr/bin/env python3
"""Phase 1 / misanchoring correction — GAME7 macrocarpon-branch substitution recount
with the CORRECT outgroup.

The manuscript count (5 macrocarpon substitutions) polarised GAME7 with S. torvum
Soltor1_07g022970, which the gene tree shows is a PARALOG (ortholog of tomato
Solyc07g055350, bs 1.000), not the GAME7 ortholog. This mirrors the GAME4 fix
(scripts/64): recount on the true GAME7 orthologs (aeth/ang/mac = the Solyc07g062510
copies) polarised by the tomato GAME7 ortholog (Solyc07g062510); torvum's GAME7-clade
candidate (Soltor1_07g025410) is reported as an alternative outgroup for comparison.

Protein MAFFT + Fitch on the fixed topology (((aeth,ang),mac),outgroup); macrocarpon-branch
amino-acid substitutions = positions where macrocarpon differs from its reconstructed ancestor.
Stdlib + MAFFT only.
"""
import subprocess, tempfile, os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROT = {
    "aeth": (ROOT/"data/proteomes/aethiopicum.fa", "Solaet3_07g036450"),
    "ang":  (ROOT/"data/proteomes/anguivi.fa",     "Solang8_07g033970"),
    "mac":  (ROOT/"data/proteomes/macrocarpon.fa", "Solmac3_07g026310"),
    "tomato": (ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta", "Solyc07g062510"),
    "tor_025410": (ROOT/"data/proteomes/torvum.fa", "Soltor1_07g025410"),
    "tor_022970_USED": (ROOT/"data/proteomes/torvum.fa", "Soltor1_07g022970"),
}
AA = set("ACDEFGHIKLMNPQRSTVWY")

def first_seq(path, idprefix):
    seqs, name = {}, None
    for ln in Path(path).read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:].split()[0]; seqs.setdefault(name, [])
        elif name is not None:
            seqs[name].append(ln.strip())
    for k, v in seqs.items():
        if k.split(".")[0] == idprefix or k.startswith(idprefix):
            return "".join(v)
    raise SystemExit(f"{idprefix} not found in {path}")

def mafft(d):
    with tempfile.NamedTemporaryFile("w", suffix=".faa", delete=False) as fh:
        for k, s in d.items(): fh.write(f">{k}\n{s}\n")
        p = fh.name
    out = subprocess.run(["mafft", "--quiet", "--auto", p], capture_output=True, text=True).stdout
    os.unlink(p)
    seqs, name = {}, None
    for ln in out.splitlines():
        if ln.startswith(">"): name = ln[1:]; seqs[name] = []
        elif name: seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}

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

def count_mac(aln, outgroup):
    # topology (((aeth,ang),mac),outgroup); macrocarpon branch = ancestor(aeth,ang,mac)->mac
    topo = ((("aeth","ang"),"mac"), outgroup)
    labels = ["aeth","ang","mac",outgroup]
    L = len(next(iter(aln.values())))
    subs = []
    for i in range(L):
        col = {lab: aln[lab][i] for lab in labels}
        if any(col[l] not in AA for l in labels): continue   # skip gapped columns
        assign = fitch(col, topo)
        anc_ingroup = assign[(("aeth","ang"),"mac")]   # ancestor of the aeth/ang/mac clade
        if assign["mac"] != anc_ingroup:
            subs.append((i+1, anc_ingroup, assign["mac"]))
    return subs

if __name__ == "__main__":
    seqs = {k: first_seq(p, i) for k,(p,i) in PROT.items()}
    print("## GAME7 macrocarpon-branch amino-acid substitutions — outgroup comparison\n")
    for og, note in [("tomato", "tomato GAME7 Solyc07g062510 (clean ortholog; GAME4-precedent polarisation)"),
                     ("tor_025410", "torvum GAME7-clade candidate Soltor1_07g025410"),
                     ("tor_022970_USED", "torvum Soltor1_07g022970 == the PARALOG used in the manuscript")]:
        aln = mafft({"aeth":seqs["aeth"],"ang":seqs["ang"],"mac":seqs["mac"], og:seqs[og]})
        subs = count_mac(aln, og)
        tag = "  <-- manuscript's wrong outgroup" if og=="tor_022970_USED" else ""
        print(f"outgroup = {og:<16} n_mac_subs = {len(subs):<3}  [{note}]{tag}")
        print("   positions (aln col: anc->mac):", ", ".join(f"{p}:{a}->{b}" for p,a,b in subs) or "none")
