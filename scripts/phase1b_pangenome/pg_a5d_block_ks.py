#!/usr/bin/env python3
"""A5d — orthologous vs paralogous MCScanX blocks by Ks. Preregistered (A5d, after A5c).
Per ae<->tomato block: median Ks of anchors (YN method via Biopython YN00 = Yang-Nielsen, same as yn00/PAML).
2-component Gaussian mixture on log10(block median Ks) -> cutoff (recent orthologous vs old paralogous/triplication).
Control GAME4 chr10 block must be ORTHOLOGOUS. Recompute A5b(b)/McNemar ORTHOLOGOUS-only, all 4 genomes;
(e) Ks(best-hit,syntenic) for ortholog-block mismatches + best-hit model completeness.
Tools: Biopython (YN00), sklearn GaussianMixture, matplotlib. Seed 20261115."""
import warnings; warnings.filterwarnings("ignore")
import re,csv,json,os,math,collections,random,pathlib
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from Bio.codonalign.codonseq import cal_dn_ds, CodonSeq
from sklearn.mixture import GaussianMixture
from scipy.stats import binomtest
random.seed(20261115)
import sys; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pg_labels as PL
ROOT=pathlib.Path(__file__).resolve().parents[2]; RES=ROOT/"results/phase1b_pangenome"
SC=ROOT/"results/phase1b_pangenome/_label_audit_inputs"   # inputs of the 2026-12-07 rebuild (see results/phase1b_pangenome/README_label_audit_fix.md)
TCDS=SC/"ITAG4.0_CDS.fasta"
aln=Align.PairwiseAligner(); aln.mode="global"; aln.open_gap_score=-11; aln.extend_gap_score=-1
aln.substitution_matrix=substitution_matrices.load("BLOSUM62")
strip=lambda s:re.sub(r"\.\d+$","",s); tg=lambda i:re.sub(r"\.\d+\.\d+$|\.\d+$","",i)
def load(path,keyfn):
    d={}
    for r in SeqIO.parse(path,"fasta"):
        k=keyfn(r)
        if k and (k not in d or len(r.seq)>len(d[k])): d[k]=str(r.seq)
    return d
def aekey(r):
    m=re.search(r"gene=gene:([^ ]+)",r.description); return m.group(1) if m else None
tprot=load(ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta", lambda r: tg(r.id))
tcds=load(TCDS, lambda r: tg(r.id))
MAXASA=200  # not needed
def ks(p1,c1,p2,c2):
    if not(p1 and c1 and p2 and c2): return None
    try:
        a=aln.align(p1,p2)[0]; A,B=str(a[0]),str(a[1]); ca=[];cb=[];i=j=0
        for x,y in zip(A,B):
            cx="---" if x=="-" else c1[i*3:i*3+3]; cy="---" if y=="-" else c2[j*3:j*3+3]
            if x!="-": i+=1
            if y!="-": j+=1
            if len(cx)==3 and len(cy)==3: ca.append(cx); cb.append(cy)
        dn,ds=cal_dn_ds(CodonSeq("".join(ca)),CodonSeq("".join(cb)),method="YN00")
        if ds is None or ds!=ds or ds<=0 or ds>5: return None
        return float(ds)
    except Exception: return None
def parse_blocks(coll,gcode):
    """return {block_id: [(ae_gene, tom_gene)]}, and gene->block_id (ae side)."""
    blocks=collections.defaultdict(list); cur=None; cross=False
    for line in open(coll):
        m=re.match(r"## Alignment (\d+):.* (\w+)&(\w+)",line)
        if m:
            cur=m.group(1); cross=(m.group(2).startswith(gcode) and m.group(3).startswith("sl")) or (m.group(3).startswith(gcode) and m.group(2).startswith("sl"))
            continue
        if not cross: continue
        am=re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)",line)
        if not am: continue
        g1,g2=am.group(1),am.group(2)
        ae=g1 if (g1.startswith("Sol") and not g1.startswith("Solyc")) else (g2 if (g2.startswith("Sol") and not g2.startswith("Solyc")) else None)
        sl=g1 if g1.startswith("Solyc") else (g2 if g2.startswith("Solyc") else None)
        if ae and sl: blocks[cur].append((ae,tg(sl)))
    g2b={}
    for b,anch in blocks.items():
        for ae,sl in anch: g2b[ae]=b
    return blocks,g2b
def block_median_ks(blocks,aeprot,aecds,nsample=6):
    bmk={}
    for b,anch in blocks.items():
        pairs=anch if len(anch)<=nsample else random.sample(anch,nsample)
        vals=[ks(aeprot.get(ae),aecds.get(ae),tprot.get(sl),tcds.get(sl)) for ae,sl in pairs]
        vals=[v for v in vals if v is not None]
        if vals: bmk[b]=float(np.median(vals))
    return bmk
def wilson(k,n):
    if n==0: return (float('nan'),)*3
    p=k/n;z=1.96;d=1+z*z/n;c=(p+z*z/(2*n))/d;h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return p,max(0,c-h),min(1,c+h)

# ---------- aethiopicum (a,b,c,d,e) ----------
aeprot=load(ROOT/"data/genomes/aethiopicum/Saethiopicum_proteins.fasta",aekey)
aecds=load(ROOT/"data/genomes/aethiopicum/Saethiopicum_cds.fasta",aekey)
blocks,g2b=parse_blocks(ROOT/"docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity","ae")
bmk=block_median_ks(blocks,aeprot,aecds)
# Gaussian mixture on log10
X=np.array([[math.log10(v)] for v in bmk.values() if v>0])
gm=GaussianMixture(2,random_state=0).fit(X)
mu=sorted(gm.means_.flatten());
# cutoff = crossover between the 2 components (scan)
xs=np.linspace(X.min(),X.max(),2000)[:,None]; lp=gm.predict(xs)
cut_log=None
for i in range(1,len(xs)):
    if lp[i]!=lp[i-1]: cut_log=float((xs[i,0]+xs[i-1,0])/2);
cut=10**cut_log if cut_log is not None else 10**((mu[0]+mu[1])/2)
ORTH=lambda b: b in bmk and bmk[b]<cut
# control
g4b=g2b.get("Solaet3_10g021600")
ctrl=dict(block=g4b,median_Ks=round(bmk.get(g4b,float('nan')),3) if g4b else None, is_orthologous=bool(ORTH(g4b)) if g4b else None)

# labels (aeth A5 classes)
cls={};synp={};lab_t={}
for line in open(RES/"Table_A5_label_audit.tsv"):
    if line.startswith(("#","gene\t")): continue
    f=line.rstrip("\n").split("\t"); cls[f[0]]=f[2]; lab_t[f[0]]=f[1]
def load_diamond(path):
    best=collections.defaultdict(dict)
    for line in open(path):
        p=line.split("\t"); qg=re.sub(r"\.\d+$","",re.sub(r"^mRNA:","",p[0])); t=tg(p[1]); best[qg][t]=max(best[qg].get(t,0.0),float(p[2]))
    return best
def maxtpm(path):
    o={};fh=open(path);fh.readline()
    for line in fh:
        f=line.rstrip("\n").split(",")
        try:o[f[0]]=max(float(x) for x in f[1:])
        except:pass
    return o
dia=load_diamond(SC/"diamond_aethiopicum_vs_tomato.tsv"); mt=maxtpm(ROOT/"data/pangenome_expression/Saet3_TPM_counts.csv")
genes_lab=PL.groups({g:dict(ids=PL.ids_of(l)) for g,l in lab_t.items()})
PART_AE=PL.partners_from_collinearity(ROOT/"docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity",lambda x:x.startswith("Solaet3"))
# recompute A5b(b) ortholog-only + McNemar + (e)
tot=mis=0; b_mc=c_mc=0; e_rows=[]; perlib=[]
for lab,gs in genes_lab.items():
    if len(gs)<2: continue
    conc=PL.syntenic_copies(lab,gs,PART_AE)
    if len(conc)!=1: continue
    syn=conc[0]
    if not ORTH(g2b.get(syn)): continue   # syntenic copy must be in an orthologous block
    tot+=1; bits={g:dia.get(g,{}).get(lab,0.0) for g in gs}; best=max(gs,key=lambda g:bits[g])
    if best!=syn:
        mis+=1
        sb=mt.get(best); ss=mt.get(syn)
        if sb is not None and ss is not None:
            if sb<1 and ss>=1: b_mc+=1
            elif ss<1 and sb>=1: c_mc+=1
        kbs=ks(aeprot.get(best),aecds.get(best),aeprot.get(syn),aecds.get(syn))
        complete=(len(aeprot.get(best,""))>=0.8*len(tprot.get(lab,"x"*99999)))
        e_rows.append(dict(label=lab,best=best,syn=syn,ks_best_syn=round(kbs,3) if kbs else None,best_complete=complete))
P,lo,hi=wilson(mis,tot)
mcn_p=binomtest(min(b_mc,c_mc),b_mc+c_mc,0.5).pvalue if (b_mc+c_mc)>0 else None
ks_recent=[r["ks_best_syn"] for r in e_rows if r["ks_best_syn"] is not None]

# ---------- other genomes (c) ortholog-only ----------
GEN={"anguivi":("Sanguivi","ag"),"macrocarpon":("Smacrocarpon","mc"),"torvum":("Storvum","tv")}
per_genome={"aethiopicum":dict(n_labels=tot,n_mismatch=mis,P=round(P,4),CI=[round(lo,4),round(hi,4)],cutoff_Ks=round(cut,3))}
for gm_,(pref,code) in GEN.items():
    coll=SC/f"mcx_{gm_}/{gm_}.collinearity"
    if not coll.exists(): per_genome[gm_]="no collinearity"; continue
    gp=load(ROOT/f"data/genomes/{gm_}/{pref}_proteins.fasta",aekey); gc=load(ROOT/f"data/genomes/{gm_}/{pref}_cds.fasta",aekey)
    gb,gg2b=parse_blocks(coll,code); gbmk=block_median_ks(gb,gp,gc)
    gORTH=lambda b: b in gbmk and gbmk[b]<cut
    gdia=load_diamond(SC/f"diamond_{gm_}_vs_tomato.tsv")
    # need classes: CONCORDANT if syntenic partner==label (from collinearity)
    syn_p=collections.defaultdict(set)
    for b,anch in gb.items():
        for ae,sl in anch: syn_p[ae].add(sl)
    gff=ROOT/f"data/genomes/{gm_}/{pref}_genes.gff3"; lbl={}
    for line in open(gff):
        if "\tgene\t" not in line: continue
        f=line.split("\t"); g=re.search(r"ID=gene:([^;]+)",f[8]); l=re.search(r"sollyc4\.0_ID=([^;]+)",f[8])
        if g and l: lbl[g.group(1)]=PL.ids_of(l.group(1))
    lg=PL.groups({g:dict(ids=l) for g,l in lbl.items()})
    def gcls(g,l): return "CONCORDANT" if l in syn_p.get(g,set()) else ("DISCORDANT" if syn_p.get(g) else "UNRESOLVED")
    t2=m2=0
    for l,gs in lg.items():
        if len(gs)<2: continue
        conc=PL.syntenic_copies(l,gs,syn_p)
        if len(conc)!=1: continue
        syn=conc[0]
        if not gORTH(gg2b.get(syn)): continue
        t2+=1; bits={g:gdia.get(g,{}).get(l,0.0) for g in gs}; b=max(gs,key=lambda g:bits[g])
        if b!=syn: m2+=1
    p2,l2,h2=wilson(m2,t2)
    per_genome[gm_]=dict(n_labels=t2,n_mismatch=m2,P=round(p2,4),CI=[round(l2,4),round(h2,4)])

# ---------- outputs ----------
RES.mkdir(parents=True,exist_ok=True)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
vals=np.array(list(bmk.values()))
fig,ax=plt.subplots(figsize=(6,4))
ax.hist(vals,bins=60,color="#4C78A8",edgecolor="white")
ax.axvline(cut,color="#B22222",ls="--",label=f"cutoff Ks={cut:.2f}")
ax.set_xlabel("block median Ks (ae vs tomato, YN)"); ax.set_ylabel("blocks"); ax.legend()
fig.tight_layout(); fig.savefig(RES/"Fig_A5d_block_ks_hist.png",dpi=200)
with open(RES/"Table_A5d_block_ks.tsv","w") as fh:
    fh.write(f"# A5d block Ks (ae-tomato, YN). cutoff Ks={cut:.3f} (2-comp Gaussian mixture on log10). ORTHOLOGOUS if median_Ks<cutoff.\n")
    fh.write("block\tn_anchors\tmedian_Ks\tclass\n")
    for b in sorted(bmk,key=lambda x:bmk[x]):
        fh.write(f"{b}\t{len(blocks[b])}\t{bmk[b]:.4f}\t{'ORTHOLOGOUS' if ORTH(b) else 'PARALOGOUS'}\n")
out=dict(cutoff_Ks=round(cut,4),mixture_means_log10=[round(m,3) for m in mu],
         n_blocks=len(bmk),n_orthologous=sum(1 for b in bmk if ORTH(b)),
         control_GAME4_chr10=ctrl,
         c_P_best_ne_syntenic_orthologonly=per_genome,
         d_mcnemar_orthologonly=dict(best_silent=b_mc,syn_silent=c_mc,p=mcn_p,
             direction="syntenic more silent" if c_mc>b_mc else ("best more silent" if b_mc>c_mc else "tie")),
         e_ortholog_mismatches=dict(n=len(e_rows),ks_best_vs_syntenic_median=round(float(np.median(ks_recent)),3) if ks_recent else None,
             frac_ks_lt_0_5=round(sum(1 for k in ks_recent if k<0.5)/len(ks_recent),3) if ks_recent else None,
             best_complete_frac=round(sum(1 for r in e_rows if r["best_complete"])/len(e_rows),3) if e_rows else None))
json.dump(out,open(RES/"a5d_block_ks.json","w"),indent=2,default=str)
print("=== A5d ===")
print(f"blocks {len(bmk)}; mixture log10 means {[round(m,2) for m in mu]}; cutoff Ks={cut:.3f}; orthologous {out['n_orthologous']}/{len(bmk)}")
print(f"CONTROL GAME4 chr10: block {g4b} median_Ks={ctrl['median_Ks']} -> {'ORTHOLOGOUS' if ctrl['is_orthologous'] else 'PARALOGOUS'}")
print(f"(c) P(best!=syntenic) ORTHOLOGOUS-only:")
for g,v in per_genome.items(): print(f"    {g}: {v}")
print(f"(d) McNemar ortholog-only: best_silent={b_mc} syn_silent={c_mc} p={mcn_p}")
print(f"(e) ortholog mismatches n={len(e_rows)}; Ks(best,syn) median={out['e_ortholog_mismatches']['ks_best_vs_syntenic_median']}, frac<0.5={out['e_ortholog_mismatches']['frac_ks_lt_0_5']}, best_complete={out['e_ortholog_mismatches']['best_complete_frac']}")
