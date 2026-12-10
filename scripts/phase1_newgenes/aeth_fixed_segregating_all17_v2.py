#!/usr/bin/env python3
"""Fixed vs segregating vs ancestral for S. aethiopicum-branch substitutions, all 17 families.
v2 (2026-11-14): CORRECTED polarisation. v1 reconstructed the (aeth,ang) ancestor with an
unrooted Fitch that broke ambiguous root ties ALPHABETICALLY (sorted(up)[0]), which ignored the
torvum outgroup and mis-called ancestral retentions as aeth-branch substitutions (e.g. GAME8 114).
v2 polarises the (aeth,ang) MRCA by the outgroup:
  - if aeth == ang           -> no terminal substitution.
  - if aeth != ang           -> the state matching the OUTGROUP (torvum ortholog if present in the
                                orthoset, else macrocarpon) is ancestral; the other is derived.
                                A terminal aeth substitution exists iff ang's state is the one that
                                matches the outgroup (so aeth carries the derived state).
                                If aeth itself matches the outgroup, aeth retains the ancestral
                                state and the change sits on the ang/mac side -> NOT an aeth sub.
                                If neither aeth nor ang matches the outgroup, the site is flagged
                                ambiguous and NOT counted.
Each surviving aeth-branch substitution is then classified against the aeth reference + 9 extra
S. aethiopicum genomes (DIAMOND best-hit ortholog, read at the aligned residue):
  fixed      = derived in all 10 (ref + 9)
  segregating= derived in 2-9 of 10
  ancestral  = derived only in the reference (1/10; ref-private)
E8 is reported NOT ASSIGNABLE (no clean 1:1 ortholog; aeth 09g023180 multi-tag chr9 2-ODD array)."""
import subprocess, glob, os, tempfile
from Bio import SeqIO
B="."
WS="scratch/ws"
MAFFT="/opt/homebrew/bin/mafft"; DMND=os.path.expanduser("~/miniconda3/bin/diamond")
PROT={"aeth":f"{B}/data/proteomes/aethiopicum.fa","ang":f"{B}/data/proteomes/anguivi.fa",
      "mac":f"{B}/data/proteomes/macrocarpon.fa","tor":f"{B}/data/proteomes/torvum.fa"}
AA=set("ACDEFGHIKLMNPQRSTVWY")
ORTH={
 "GAME1":("Solaet3_07g025830","Solang8_07g023950","Solmac3_07g016130","Soltor1_07g014640"),
 "GAME2":("Solaet3_07g025770","Solang8_07g023880","Solmac3_07g016090","Soltor1_10g021360"),
 "GAME4":("Solaet3_10g021600","Solang8_10g021550","Solmac3_10g020950",None),
 "GAME6":("Solaet3_07g025820","Solang8_07g023940","Solmac3_07g016120","Soltor1_07g014630"),
 "GAME7":("Solaet3_07g036450","Solang8_07g033970","Solmac3_07g026310",None),
 "GAME11":("Solaet3_07g025790","Solang8_07g023890","Solmac3_07g016110","Soltor1_07g014620"),
 "GAME17":("Solaet3_07g008740","Solang8_07g008430","Solmac3_04g007630",None),
 "GAME18":("Solaet3_12g007260","Solang8_12g006750","Solmac3_12g006910",None),
 "SGT1":("Solaet3_06g003210","Solang8_06g003230","Solmac3_06g002520","Soltor1_06g002360"),
 "SGT2":("Solaet3_09g014820","Solang8_09g015760","Solmac3_09g015590","Soltor1_09g015120"),
 "SGT3":("Solaet3_11g011340","Solang8_11g011030","Solmac3_11g010490","Soltor1_11g011990"),
 "GAME12":("Solaet3_10g021610","Solang8_10g021560","Solmac3_10g020960","Soltor1_03g000420"),
 "GAME15":("Solaet3_07g025750","Solang8_07g023860","Solmac3_07g016070","Soltor1_07g014560"),
 "GAME9_ERF":("Solaet3_01g025970","Solang8_01g026960","Solmac3_01g025120","Soltor1_01g025910"),
 "GAME31":("Solaet3_01g001010","Solang8_01g001030","Solmac3_01g001170","Soltor1_01g001120"),
 "GAME8":("Solaet3_06g020000","Solang8_06g020210","Solmac3_06g018390","Soltor1_06g019490"),
 "E8":("Solaet3_09g023180","Solang8_09g024640",None,"Soltor1_09g024470"),
}
NOT_ASSIGNABLE={"E8":"no clean 1:1 ortholog (aeth 09g023180 multi-tag; chr9 2-ODD array; best-hit trap)"}
def getseq(path,gid):
    for r in SeqIO.parse(path,"fasta"):
        rid=r.id[5:] if r.id.startswith("mRNA:") else r.id
        if rid.split(".")[0]==gid: return str(r.seq).replace("-","")
    return None
def aeth_subs(aln,sp):
    """Return list of (aeth_resnum, ancAA, derAA) for terminal aeth substitutions, outgroup-polarised.
       Outgroup = torvum if present in orthoset else macrocarpon (deepest available)."""
    if "tor" in sp: outg="tor"
    elif "mac" in sp: outg="mac"
    else: return []            # no outgroup -> cannot polarise
    L=len(aln["aeth"]); subs=[]; ambg=[]
    for i in range(L):
        a=aln["aeth"][i]; g=aln["ang"][i]; o=aln[outg][i]
        if a not in AA or g not in AA or o not in AA: continue
        if a==g: continue                      # no terminal change on aeth
        # aeth != ang: polarise by outgroup
        if a==o:        continue               # aeth matches outgroup -> ancestral retention (ang/mac side changed)
        elif g==o:      anc=g                   # ang matches outgroup -> ang ancestral -> aeth derived
        else:           ambg.append(i); continue  # neither matches outgroup -> ambiguous, skip
        r=sum(1 for j in range(i+1) if aln["aeth"][j]!="-")
        subs.append((r,anc,a))
    return subs
def run(gene):
    if gene in NOT_ASSIGNABLE:
        return (gene,"NOT_ASSIGNABLE","NA","NA","NA","NA",NOT_ASSIGNABLE[gene])
    ids=ORTH[gene]; names=["aeth","ang","mac","tor"]; seqs={}
    for nm,gid in zip(names,ids):
        if gid is None: continue
        s=getseq(PROT[nm],gid)
        if s: seqs[nm]=s
    if "aeth" not in seqs or "ang" not in seqs: return (gene,"NO_ORTHOSET",0,0,0,0,"")
    with tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False) as fh:
        for nm in seqs: fh.write(f">{nm}\n{seqs[nm]}\n")
        inf=fh.name
    out=subprocess.run([MAFFT,"--localpair","--maxiterate","1000",inf],capture_output=True,text=True).stdout
    aln={}; cur=None
    for ln in out.splitlines():
        if ln.startswith(">"): cur=ln[1:].strip(); aln[cur]=[]
        elif cur: aln[cur].append(ln.strip())
    aln={k:"".join(v) for k,v in aln.items()}; os.unlink(inf)
    subs=aeth_subs(aln,list(seqs.keys()))
    if not subs: return (gene,"OK",0,0,0,0,"")
    aeth_id=ids[0]; aeth_seq=seqs["aeth"]
    qf=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False); qf.write(f">{aeth_id}\n{aeth_seq}\n"); qf.close()
    hits={}
    for d in sorted(glob.glob(f"{WS}/Saet_*")):
        acc=os.path.basename(d); pfs=glob.glob(f"{d}/*proteins.fasta")
        if not pfs: continue
        pf=pfs[0]
        with tempfile.TemporaryDirectory() as td:
            db=f"{td}/db"; subprocess.run([DMND,"makedb","--in",pf,"--db",db],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=True)
            o=subprocess.run([DMND,"blastp","--query",qf.name,"--db",db,"--outfmt","6","sseqid","--max-target-seqs","1","--more-sensitive","-e","1e-10","--quiet"],capture_output=True,text=True).stdout.strip()
        if o:
            hid=o.split("\n")[0].split("\t")[0].replace("mRNA:","").split()[0].split(".")[0]
            hs=getseq(pf,hid)
            if hs: hits[acc]=hs
    os.unlink(qf.name)
    allseqs={"REF":aeth_seq}; allseqs.update(hits)
    with tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False) as fh:
        for k,s in allseqs.items(): fh.write(f">{k}\n{s}\n")
        inf2=fh.name
    out2=subprocess.run([MAFFT,"--localpair","--maxiterate","1000",inf2],capture_output=True,text=True).stdout
    a2={}; cur=None
    for ln in out2.splitlines():
        if ln.startswith(">"): cur=ln[1:].strip(); a2[cur]=[]
        elif cur: a2[cur].append(ln.strip())
    a2={k:"".join(v) for k,v in a2.items()}; os.unlink(inf2)
    ref=a2["REF"]; res2col={}; r=0
    for c in range(len(ref)):
        if ref[c]!="-": r+=1; res2col[r]=c
    n_acc=len(hits); fixed=seg=anc=0; detail=[]
    for (res,ancAA,derAA) in subs:
        c=res2col.get(res)
        if c is None: continue
        nd=1
        for acc,s in hits.items():
            if a2[acc][c]==derAA: nd+=1
        tot=1+n_acc
        if nd==tot: fixed+=1; cl="fixed"
        elif nd==1: anc+=1; cl="ancestral(ref-private)"
        else: seg+=1; cl=f"seg{nd}/{tot}"
        detail.append(f"{res}{ancAA}>{derAA}:{cl}")
    return (gene,"OK",len(subs),fixed,seg,anc,"; ".join(detail))
if __name__=="__main__":
    order=["GAME1","GAME2","GAME4","GAME6","GAME7","GAME11","GAME12","GAME8","GAME31","GAME17","GAME18","E8","GAME9_ERF","GAME15","SGT1","SGT2","SGT3"]
    print("gene\tstatus\tn_aeth_subs\tfixed\tsegregating\tancestral\tdetail")
    for g in order:
        r=run(g); print("\t".join(str(x) for x in r))
