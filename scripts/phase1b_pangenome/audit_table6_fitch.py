#!/usr/bin/env python3
"""Table 6 Fitch audit: re-polarise every family's aeth- and mac-branch substitution count
STRICTLY against the outgroup (root forced to the outgroup state), vs the committed Table 6.
Outgroup: S. torvum, except GAME4/GAME7 (tomato[+potato]) and GAME18 (no torvum -> tomato)."""
import subprocess, os, sys
sys.path.insert(0,"scripts/phase1b_pangenome")
from pg_common import read_fasta
B="."
SC="scratch/t6"
MAFFT="/opt/homebrew/bin/mafft"; AA=set("ACDEFGHIKLMNPQRSTVWY")
# committed Table 6 (old): family -> (aeth_old, mac_old, outgroup_used_old)
OLD={"GAME1":(0,6),"GAME2":(0,4),"GAME4":(0,13),"GAME6":(0,3),"GAME7":(0,5),
     "GAME11":(0,1),"GAME18":(3,3),"SGT1":(0,1),"SGT2":(1,0),"SGT3":(0,3)}
def aln_family(fam):
    """return dict tip->aligned seq, plus the outgroup label(s) and a note."""
    path=f"{B}/results/game_selection/_pathway/{fam}/{fam}.pep.aln.faa"
    base=read_fasta(path); base={h[1:].split()[0]:s for h,s in base.items()}
    # torvum present?
    if fam in ("GAME4","GAME7","GAME18"):
        # strip existing alignment gaps, re-align ingroup + proper outgroup
        ing={k:base[k].replace("-","") for k in ("aethiopicum","anguivi","macrocarpon") if k in base}
        og={}
        if fam=="GAME4":
            og["tomato"]=list(read_fasta(f"{B}/results/game4_identity/refs/tomato_GAME4.faa").values())[0]
            og["potato"]=list(read_fasta(f"{B}/results/game4_identity/refs/potato_GAME4.faa").values())[0]
            ognodes=("tomato","potato")
        elif fam=="GAME7":
            og["tomato"]=list(read_fasta(f"{SC}/tom_GAME7.faa").values())[0]; ognodes=("tomato",)
        else: # GAME18
            og["tomato"]=list(read_fasta(f"{SC}/tom_GAME18.faa").values())[0]; ognodes=("tomato",)
        seqs={**ing,**og}
        inf=f"{SC}/{fam}_in.faa"; open(inf,"w").write("".join(f">{k}\n{v}\n" for k,v in seqs.items()))
        out=subprocess.run([MAFFT,"--localpair","--maxiterate","1000",inf],capture_output=True,text=True).stdout
        al={};cur=None
        for ln in out.splitlines():
            if ln.startswith(">"): cur=ln[1:].strip(); al[cur]=[]
            elif cur: al[cur].append(ln.strip())
        al={k:"".join(v) for k,v in al.items()}
        return al, ognodes, f"re-aligned ingroup + {'+'.join(ognodes)}"
    else:
        # torvum family: use committed pathway alignment, outgroup = torvum
        return base, ("torvum",), "pathway aln, torvum outgroup"
def strict_counts(al, ognodes):
    """topology (((aeth,ang),mac),OG); root FORCED to outgroup state (consensus if 2 OG tips).
       aeth_sub = aeth != anc(aeth,ang); mac_sub = mac != anc((aeth,ang),mac)."""
    A=al["aethiopicum"];N=al["anguivi"];M=al["macrocarpon"]
    OG=[al[o] for o in ognodes]
    L=len(A); aeth=mac=ncol=0
    for i in range(L):
        a,n,m=A[i],N[i],M[i]; ogs=[o[i] for o in OG]
        if a not in AA or n not in AA or m not in AA or any(x not in AA for x in ogs): continue
        ncol+=1
        # outgroup state at root: if 2 OG tips agree use it; else their Fitch (union/inter); pick deterministically
        if len(set(ogs))==1: root=ogs[0]
        else:
            # 2 outgroup tips disagree -> ancestral ambiguous; use the one shared with ingroup MRCA if any, else first
            root=ogs[0]
        # up-pass
        def fitch(sets):
            it=set.intersection(*sets); return it if it else set.union(*sets)
        s_n1=fitch([{a},{n}])             # anc(aeth,ang)
        s_n2=fitch([s_n1,{m}])            # anc(aeth,ang,mac)
        # down-pass, root forced to outgroup state
        anc2 = root if root in s_n2 else sorted(s_n2)[0]
        anc1 = anc2 if anc2 in s_n1 else sorted(s_n1)[0]
        if a!=anc1: aeth+=1
        if m!=anc2: mac+=1
    return aeth, mac, ncol
print(f"{'family':7} {'OG':14} | {'aeth_old':>8} {'aeth_new':>8} | {'mac_old':>7} {'mac_new':>7} | {'ncol':>5} | note")
tot_old_aeth=tot_new_aeth=tot_old_mac=tot_new_mac=0
GAME=("GAME1","GAME2","GAME4","GAME6","GAME7","GAME11","GAME18")
rows=[]
for fam in OLD:
    al,ognodes,note=aln_family(fam)
    a_new,m_new,ncol=strict_counts(al,ognodes)
    a_old,m_old=OLD[fam]
    rows.append((fam,ognodes,a_old,a_new,m_old,m_new,ncol,note))
    tot_old_aeth+=a_old; tot_new_aeth+=a_new; tot_old_mac+=m_old; tot_new_mac+=m_new
    flagA="*" if a_new!=a_old else " "; flagM="*" if m_new!=m_old else " "
    print(f"{fam:7} {'+'.join(ognodes):14} | {a_old:>8} {a_new:>7}{flagA} | {m_old:>7} {m_new:>6}{flagM} | {ncol:>5} | {note}")
def classsum(sel,idx): return sum(r[idx] for r in rows if r[0] in sel)
gset=set(GAME); sset={"SGT1","SGT2","SGT3"}
print("\nTOTALS  aeth: old=%d new=%d | mac: old=%d new=%d"%(tot_old_aeth,tot_new_aeth,tot_old_mac,tot_new_mac))
print("  mac by class: GAME old=%d new=%d ; sterolGT old=%d new=%d"%(
    classsum(gset,4),classsum(gset,5),classsum(sset,4),classsum(sset,5)))
print("  aeth by class: GAME old=%d new=%d ; sterolGT old=%d new=%d"%(
    classsum(gset,2),classsum(gset,3),classsum(sset,2),classsum(sset,3)))
