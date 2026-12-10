#!/usr/bin/env python3
"""A5 H3 — genome-wide Gilo-Shum per-gene F_ST (Bhatia/Hudson ratio-of-sums, gene body +/-2kb; = Table 5),
then outlier rate (>=95th pct genome-wide) DISCORDANT vs CONCORDANT (Fisher). Fills Table_A5 FST column.
Reads per-group AC/AN from `bcftools +fill-tags -S groups -t AC,AN` piped through `bcftools query`.
Tools: bcftools (eggplant-phase1) + python/scipy. Seed 20261115 (deterministic)."""
import sys,re,os,json,subprocess,collections,math,pathlib
from scipy.stats import fisher_exact
ROOT=pathlib.Path(__file__).resolve().parents[2]
GFF=ROOT/"data/genomes/aethiopicum/Saethiopicum_genes.gff3"
VCF=ROOT/"results/cluster_pull/variants/reseq.snps.filtered.vcf.gz"
RES=ROOT/"results/phase1b_pangenome"
GROUPS=sys.argv[1]; BCF=os.environ.get("BCFTOOLS","bcftools")
PAD=2000
# gene windows per chrom
genes={}; per_chr=collections.defaultdict(list)
for line in open(GFF):
    if "\tgene\t" not in line: continue
    f=line.rstrip().split("\t"); a=f[8]
    gid=re.search(r"ID=gene:([^;]+)",a); lab=re.search(r"sollyc4\.0_ID=",a)
    if not gid or not lab: continue
    gid=gid.group(1); genes[gid]=dict(num=0.0,den=0.0,ns=0)
    per_chr[f[0]].append((int(f[3])-PAD,int(f[4])+PAD,gid))
for c in per_chr: per_chr[c].sort()
# stream bcftools
cmd=f'{BCF} +fill-tags {VCF} -- -S {GROUPS} -t AC,AN | {BCF} query -f "%CHROM\\t%POS\\t%AN_gilo\\t%AC_gilo\\t%AN_shum\\t%AC_shum\\n"'
p=subprocess.Popen(cmd,shell=True,stdout=subprocess.PIPE,text=True,bufsize=1<<20)
cur=None; gi=0; active=[]
nsnp=0
for line in p.stdout:
    try:
        chrom,pos,an1,ac1,an2,ac2=line.rstrip().split("\t")
        pos=int(pos); an1=int(an1); ac1=int(ac1); an2=int(an2); ac2=int(ac2)
    except: continue
    if an1<2 or an2<2: continue
    nsnp+=1
    p1=ac1/an1; p2=ac2/an2
    num=(p1-p2)**2 - p1*(1-p1)/(an1-1) - p2*(1-p2)/(an2-1)
    den=p1*(1-p2)+p2*(1-p1)
    if den<=0: continue
    if chrom!=cur:
        cur=chrom; gi=0; active=[]; glist=per_chr.get(chrom,[])
    glist=per_chr.get(chrom,[])
    while gi<len(glist) and glist[gi][0]<=pos:
        active.append(glist[gi]); gi+=1
    active=[g for g in active if g[1]>=pos]
    for s,e,gid in active:
        if s<=pos<=e:
            genes[gid]["num"]+=num; genes[gid]["den"]+=den; genes[gid]["ns"]+=1
p.wait()
# per-gene FST
fst={gid:(g["num"]/g["den"]) for gid,g in genes.items() if g["den"]>0 and g["ns"]>=1}
import numpy as np
vals=np.array([max(v,0) for v in fst.values()])
thr=float(np.percentile(vals,95)) if len(vals) else float("nan")
# merge class from Table_A5
cls={}
for line in open(RES/"Table_A5_label_audit.tsv"):
    if line.startswith(("#","gene\t")): continue
    f=line.rstrip("\n").split("\t"); cls[f[0]]=f[2]
def outlier(gid): return gid in fst and max(fst[gid],0)>=thr
D=[g for g in cls if cls[g]=="DISCORDANT" and g in fst]; C=[g for g in cls if cls[g]=="CONCORDANT" and g in fst]
a=sum(outlier(g) for g in D); b=len(D)-a; c=sum(outlier(g) for g in C); d=len(C)-c
orr,pv=fisher_exact([[a,b],[c,d]])
aa,bb,cc,dd=a+.5,b+.5,c+.5,d+.5; lor=math.log(aa*dd/(bb*cc)); se=math.sqrt(1/aa+1/bb+1/cc+1/dd)
ci=(math.exp(lor-1.96*se),math.exp(lor+1.96*se))
# rewrite Table_A5 FST column
lines=open(RES/"Table_A5_label_audit.tsv").read().split("\n"); out=[]
for line in lines:
    if line.startswith("#") or line.startswith("gene\t") or not line.strip(): out.append(line); continue
    f=line.split("\t"); g=f[0]; f[-1]=f"{max(fst[g],0):.4f}" if g in fst else "NA"; out.append("\t".join(f))
open(RES/"Table_A5_label_audit.tsv","w").write("\n".join(out))
with open(RES/"a5_h3_pergene_fst.tsv","w") as fh:   # unrounded per-gene FST (class-independent)
    fh.write("gene\tnum\tden\tn_snp\tfst\n")
    for gid,g in genes.items():
        if gid in fst: fh.write(f"{gid}\t{g['num']!r}\t{g['den']!r}\t{g['ns']}\t{fst[gid]!r}\n")
res=dict(n_snps_used=nsnp,n_genes_with_fst=len(fst),fst_95th_pct=round(thr,4),
         H3_table_disc_outlier=[a,b,c,d],OR=round(orr,3),p=pv,CI95=[round(x,3) for x in ci])
json.dump(res,open(RES/"a5_h3_fst.json","w"),indent=2,default=str)
print(f"SNPs used: {nsnp}; genes with FST: {len(fst)}; 95th pct FST: {thr:.4f}")
print(f"H3 outlier DISCORDANT vs CONCORDANT: table[D_out,D_no,C_out,C_no]={[a,b,c,d]} OR={orr:.2f} CI={tuple(round(x,2) for x in ci)} p={pv:.3e}")
