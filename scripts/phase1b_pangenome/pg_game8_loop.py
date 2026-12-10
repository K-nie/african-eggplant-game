#!/usr/bin/env python3
"""GAME8 25R/25S loop across the 25-species pangenome. For each species' GAME8 ORTHOLOG (from the
tree-verified copy-number pipeline, ortholog_members.json), align to the SmGAME8-25R and SlGAME8-25S
references and score the 25R-diagnostic 12-aa loop (SRNEQNPSKTGR). Loop present -> 25R (makes the
Delta5-unsaturated, solasodine/SGA-type product); loop absent -> 25S (tomato, saturated tomatine)."""
import sys, os, json, subprocess, tempfile
sys.path.insert(0,os.path.dirname(__file__))
from pg_common import read_fasta, LONG, MAFFT
BASE="."
LOOP="SRNEQNPSKTGR"   # 25R-specific 12-aa insertion (Jozwiak 2025)
def main():
    mem=json.load(open(f"{BASE}/results/phase1b_pangenome/ortholog_members.json"))["GAME8"]
    # references
    refs={}
    for rr in read_fasta(f"{BASE}/results/phase1_anchor/GAME8_tree.faa").items():
        pass
    reff=read_fasta(f"{BASE}/results/phase1_anchor/GAME8_tree.faa")
    for h,s in reff.items():
        hid=h[1:].split()[0]
        if hid=="REF_SmGAME8_25R": refs["REF_SmGAME8_25R"]=s.replace("-","")
        if hid.startswith("REF_SlGAME8"): refs["REF_SlGAME8_25S"]=s.replace("-","")
    # gather one ortholog protein per species (if multiple copies, score each; report species call = any-25R)
    prot={}
    seqs={}
    rows=[]
    seqs.update(refs)
    percopy=[]
    import glob
    for sp,genes in mem.items():
        if not genes: continue
        P={h[1:].split()[0]:s for h,s in read_fasta(f"{LONG}/{sp}.faa").items()}
        for g in genes:
            if g in P: seqs[f"{sp}__{g}"]=P[g]; percopy.append((sp,g))
    # align all
    inf=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False)
    for k,s in seqs.items(): inf.write(f">{k}\n{s}\n")
    inf.close()
    out=subprocess.run([MAFFT,"--auto","--quiet",inf.name],capture_output=True,text=True).stdout
    os.unlink(inf.name)
    aln={};cur=None
    for ln in out.splitlines():
        if ln.startswith(">"): cur=ln[1:].strip(); aln[cur]=[]
        elif cur: aln[cur].append(ln.strip())
    aln={k:"".join(v) for k,v in aln.items()}
    # loop columns = columns spanned by the 25R reference's LOOP motif
    r25=aln["REF_SmGAME8_25R"]
    # find ungapped 25R residue positions of LOOP
    ungap=r25.replace("-","")
    i=ungap.find(LOOP)
    assert i>=0, "loop not in 25R ref"
    # map 25R residue index -> column
    res2col={}; r=0
    for c,ch in enumerate(r25):
        if ch!="-": res2col[r]=c; r+=1
    loopcols=[res2col[j] for j in range(i,i+len(LOOP))]
    def loopscore(tip):
        s=aln[tip]; occ=sum(1 for c in loopcols if s[c]!="-")
        return occ
    print(f"25R loop columns (n={len(loopcols)}); occupancy>=6 => 25R-like (has loop), <=3 => 25S-like")
    # per species: max loop occupancy across copies
    from collections import defaultdict
    spocc=defaultdict(int); spdetail=defaultdict(list)
    for sp,g in percopy:
        occ=loopscore(f"{sp}__{g}"); spocc[sp]=max(spocc[sp],occ); spdetail[sp].append((g,occ))
    print(f"\nREF SmGAME8_25R occ={loopscore('REF_SmGAME8_25R')}/12 ; REF SlGAME8_25S occ={loopscore('REF_SlGAME8_25S')}/12")
    print("\nspecies\tn_GAME8_copies\tmax_loop_occ/12\tcall")
    order=sorted(spocc, key=lambda s:(-spocc[s],s))
    results={}
    for sp in order:
        occ=spocc[sp]; call="25R(has loop)" if occ>=6 else ("25S(no loop)" if occ<=3 else "ambiguous")
        results[sp]=(len(spdetail[sp]),occ,call)
        print(f"{sp}\t{len(spdetail[sp])}\t{occ}\t{call}")
    json.dump({k:list(v) for k,v in results.items()}, open(f"{BASE}/results/phase1b_pangenome/game8_25R25S_by_species.json","w"),indent=0)
if __name__=="__main__": main()
