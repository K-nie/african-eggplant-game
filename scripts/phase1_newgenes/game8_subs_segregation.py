#!/usr/bin/env python3
"""GAME8 aethiopicum-branch substitution audit:
 - list the aeth-branch (020000 = Solyc06g061027 ortholog) amino-acid changes (Fitch on the
   4-taxon orthoset), mapped to aeth_020000 residue numbers;
 - at each, report states across: ortholog(aeth 020000), anguivi, mac, tor, PARALOG(aeth 020010),
   SmGAME8(25R ref), SlGAME8(25S ref), and the 9 extra S. aethiopicum accession orthologs;
 - flag anguivi-shared (stem vs terminal) and fixed-vs-segregating across the 9 accessions."""
import subprocess, glob, os, re
from Bio import SeqIO

BASE="."
WS="scratch/ws"
MAFFT="/opt/homebrew/bin/mafft"
PROT=f"{BASE}/data/proteomes/aethiopicum.fa"
TREEFAA=f"{BASE}/results/phase1_anchor/GAME8_tree.faa"
AA=set("ACDEFGHIKLMNPQRSTVWY")

def getseq(path, gid):
    for r in SeqIO.parse(path,"fasta"):
        rid=r.id
        if rid.startswith("mRNA:"): rid=rid[5:]
        base=rid.split(".")[0]
        if base==gid or rid==gid or base.endswith(gid):
            return str(r.seq).replace("-","")
    return None

# orthoset genes (aeth=020000 ortholog)
ORTH={"aethiopicum":"Solaet3_06g020000","anguivi":"Solang8_06g020210",
      "macrocarpon":"Solmac3_06g018390","torvum":"Soltor1_06g019490"}
seqs={}
for sp,gid in ORTH.items():
    # orthoset peptides are in the committed pep.faa (renamed); pull raw from proteome by id
    sp_fa={"aethiopicum":"aethiopicum","anguivi":"anguivi","macrocarpon":"macrocarpon","torvum":"torvum"}[sp]
    seqs[sp]=getseq(f"{BASE}/data/proteomes/{sp_fa}.fa", gid)

# paralog + refs
seqs["aeth_PARALOG_020010"]=getseq(f"{BASE}/data/proteomes/aethiopicum.fa","Solaet3_06g020010")
for r in SeqIO.parse(TREEFAA,"fasta"):
    if r.id=="REF_SmGAME8_25R": seqs["REF_SmGAME8_25R"]=str(r.seq).replace("-","")
    if r.id.startswith("REF_SlGAME8"): seqs["REF_SlGAME8_25S"]=str(r.seq).replace("-","")

# 9 accession orthologs (best-hit IDs from within_species.tsv)
acc_hits={}
with open(f"{BASE}/results/phase1_newgenes/GAME8/GAME8.within_species.tsv") as fh:
    next(fh)
    for ln in fh:
        f=ln.split("\t"); acc=f[0]; hid=f[1].replace("mRNA:","").split()[0]
        acc_hits[acc]=hid
for acc,hid in acc_hits.items():
    protf=glob.glob(f"{WS}/{acc}/*proteins.fasta")[0]
    s=getseq(protf, hid.split(".")[0])
    seqs[acc]=s

# master alignment
infa="/tmp/game8_master.in.faa"; alnfa="/tmp/game8_master.aln.faa"
with open(infa,"w") as fh:
    for k,s in seqs.items():
        if s is None: print("MISSING",k); continue
        fh.write(f">{k}\n{s}\n")
subprocess.run([MAFFT,"--localpair","--maxiterate","1000",infa],
               stdout=open(alnfa,"w"),stderr=subprocess.DEVNULL,check=True)
aln={r.id:str(r.seq) for r in SeqIO.parse(alnfa,"fasta")}
L=len(next(iter(aln.values())))

# Fitch on the 4 orthoset taxa within the master alignment, topology (((aeth,ang),mac),tor)
def fitch(states, topo):
    up={}
    def post(n):
        if isinstance(n,str): up[n]={states[n]}; return up[n]
        s=[post(c) for c in n]; inter=set.intersection(*s)
        up[n]=inter if inter else set.union(*s); return up[n]
    post(topo)
    assign={}
    def pre(n,ps):
        if isinstance(n,str): assign[n]=states[n]; return
        assign[n]=ps if (ps is not None and ps in up[n]) else sorted(up[n])[0]
        for c in n: pre(c,assign[n])
    pre(topo,None); return assign
topo=((("aethiopicum","anguivi"),"macrocarpon"),"torvum")

# residue index in aeth_020000 per alignment column
aeth_aln=aln["aethiopicum"]
col2res={}; r=0
for c in range(L):
    if aeth_aln[c]!="-": r+=1; col2res[c]=r
    else: col2res[c]=None

acc_keys=[a for a in acc_hits]
print("# GAME8 aeth-branch substitutions (ortholog 020000), states across all sequences")
print("# cols where aeth(020000) != reconstructed (aeth,ang) ancestor")
print("resAA\tanc>aeth\tanguivi\tmac\ttor\tPARALOG\tSmGAME8_25R\tSlGAME8_25S\tacc_derived/9\tacc_states\tcall")
n_sub=0; rows=[]
for c in range(L):
    col={t:aln[t][c] for t in ["aethiopicum","anguivi","macrocarpon","torvum"]}
    if any(col[t] not in AA for t in col): continue
    a=fitch(col,topo)
    anc=a[(("aethiopicum","anguivi"),"macrocarpon")]  # ancestor of (aeth,ang,mac)? no -> need (aeth,ang)
    anc_ae=a[("aethiopicum","anguivi")]               # ancestor of (aeth,ang) = aeth-branch parent
    if a["aethiopicum"]!=anc_ae:
        n_sub+=1
        res=col2res[c]; aethAA=a["aethiopicum"]
        ang=aln["anguivi"][c]; mac=aln["macrocarpon"][c]; tor=aln["torvum"][c]
        par=aln.get("aeth_PARALOG_020010","-"*L)[c]
        sm=aln.get("REF_SmGAME8_25R","-"*L)[c]; sl=aln.get("REF_SlGAME8_25S","-"*L)[c]
        # accessions
        accst=[aln[k][c] if k in aln else "?" for k in acc_keys]
        nderiv=sum(1 for x in accst if x==aethAA)
        anguivi_shared = (ang==aethAA)
        fixed = (nderiv==len(acc_keys))
        call=[]
        call.append("anguivi-SHARED(stem)" if anguivi_shared else "aeth-terminal")
        call.append("FIXED/9" if fixed else ("segregating %d/9"%nderiv if nderiv>0 else "absent-in-9(ref-private)"))
        rows.append((res,anc_ae,aethAA,ang,mac,tor,par,sm,sl,nderiv,"".join(accst),"; ".join(call)))
for (res,anc,aethAA,ang,mac,tor,par,sm,sl,nderiv,accst,call) in rows:
    print(f"{res}\t{anc}>{aethAA}\t{ang}\t{mac}\t{tor}\t{par}\t{sm}\t{sl}\t{nderiv}/9\t{accst}\t{call}")
print(f"\n# total aeth-branch substitutions = {n_sub}")
print(f"# accession order: {acc_keys}")
