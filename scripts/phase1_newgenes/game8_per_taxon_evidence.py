#!/usr/bin/env python3
"""GAME8 per-taxon residue evidence for all 11 originally-called aeth positions, incl. 9 accessions.
Independent reproduction from committed data + accession proteomes. Emits the corrected polarity call."""
import subprocess, glob, os, tempfile
from Bio import SeqIO
B="."
WS="scratch/ws"
MAFFT="/opt/homebrew/bin/mafft"; DMND=os.path.expanduser("~/miniconda3/bin/diamond"); AA=set("ACDEFGHIKLMNPQRSTVWY")
def getseq(path,gid):
    for r in SeqIO.parse(path,"fasta"):
        rid=r.id[5:] if r.id.startswith("mRNA:") else r.id
        if rid.split(".")[0]==gid: return str(r.seq).replace("-","")
    return None
P=f"{B}/data/proteomes/aethiopicum.fa"
master={"aeth_GAME8":getseq(P,"Solaet3_06g020000"),"ang":getseq(f"{B}/data/proteomes/anguivi.fa","Solang8_06g020210"),
        "mac":getseq(f"{B}/data/proteomes/macrocarpon.fa","Solmac3_06g018390"),"tor":getseq(f"{B}/data/proteomes/torvum.fa","Soltor1_06g019490"),
        "paralog":getseq(P,"Solaet3_06g020010")}
for rr in SeqIO.parse(f"{B}/results/phase1_anchor/GAME8_tree.faa","fasta"):
    if rr.id=="REF_SmGAME8_25R": master["SmGAME8_25R"]=str(rr.seq).replace("-","")
    if rr.id.startswith("REF_SlGAME8"): master["SlGAME8_25S"]=str(rr.seq).replace("-","")
# 9 accession orthologs via within_species.tsv best-hit IDs
accs={}
with open(f"{B}/results/phase1_newgenes/GAME8/GAME8.within_species.tsv") as fh:
    next(fh)
    for ln in fh:
        f=ln.split("\t"); acc=f[0]; hid=f[1].replace("mRNA:","").split()[0].split(".")[0]
        pf=glob.glob(f"{WS}/{acc}/*proteins.fasta")[0]
        accs[acc]=getseq(pf,hid)
master.update(accs)
inf=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False)
for k,s in master.items(): inf.write(f">{k}\n{s}\n")
inf.close()
out=subprocess.run([MAFFT,"--localpair","--maxiterate","1000",inf.name],capture_output=True,text=True).stdout
aln={};cur=None
for ln in out.splitlines():
    if ln.startswith(">"): cur=ln[1:].strip(); aln[cur]=[]
    elif cur: aln[cur].append(ln.strip())
aln={k:"".join(v) for k,v in aln.items()}
ref=aln["aeth_GAME8"]; res2col={}; r=0
for c,ch in enumerate(ref):
    if ch!="-": r+=1; res2col[r]=c
POS=[56,78,83,114,126,131,168,175,305,493,498]
accord=list(accs.keys())
cols=["res","aeth","ang","mac","tor_OUT","paralog","SlGAME8_25S","SmGAME8_25R"]+[a.replace("Saet_","acc_") for a in accord]+["n_derived/10","polarity_corrected"]
print("\t".join(cols))
for p in POS:
    c=res2col[p]
    a=aln["aeth_GAME8"][c]; g=aln["ang"][c]; mc=aln["mac"][c]; t=aln["tor"][c]
    pa=aln["paralog"][c]; s25=aln["SlGAME8_25S"][c]; r25=aln["SmGAME8_25R"][c]
    accstates=[aln[acc][c] for acc in accord]
    # corrected polarity
    if a==g: call="no-change(aeth==ang)"
    elif a==t: call="ANCESTRAL-RETENTION(aeth==tor; NOT an aeth sub)"
    elif g==t:
        nd=1+sum(1 for x in accstates if x==a)
        cl="fixed" if nd==10 else ("ref-private" if nd==1 else f"segregating {nd}/10")
        call=f"AETH-DERIVED {t}>{a}; {cl}"
    else: call="AMBIGUOUS"
    nd=1+sum(1 for x in accstates if x==a)
    print("\t".join([str(p),a,g,mc,t,pa,s25,r25]+accstates+[f"{nd}/10",call]))
