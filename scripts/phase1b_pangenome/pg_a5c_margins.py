#!/usr/bin/env python3
"""A5c — bitscore margin, orthogroup resolvability, cross-genome replication. Preregistered (A5c, after A5b).
(a) margin=(best-syntenic bit)/best for the 1385 aeth labels; distribution for the 382 mismatches, frac <1%/<5%.
(b) mismatches cross-tabulated by LOCAL/DISTANT (best-hit copy) x margin bin.
(c) McNemar silence (best-hit vs syntenic) stratified by LOCAL/DISTANT and margin bin; direction per stratum.
(d) for mismatches, are best-hit and syntenic copies in the same OrthoFinder orthogroup?
(e) per-genome (ang/mac/tor) via the MCScanX runs: P(best!=syntenic)+CI, margins.
Tools: python/scipy; DIAMOND+MCScanX done upstream. Seed 20261115 (deterministic). No manuscript text."""
import re,csv,json,os,math,collections,glob,pathlib
from scipy.stats import binomtest
import sys; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pg_labels as PL
ROOT=pathlib.Path(__file__).resolve().parents[2]; RES=ROOT/"results/phase1b_pangenome"
SC=ROOT/"results/phase1b_pangenome/_label_audit_inputs"   # inputs of the 2026-12-07 rebuild (see results/phase1b_pangenome/README_label_audit_fix.md)
TOM_GFF=ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff"
OG_TSV=ROOT/"data/orthofinder_out/Results_Aug19/Orthogroups/Orthogroups.tsv"
strip=lambda s:re.sub(r"\.\d+$","",s)
def tgene(p):return re.sub(r"\.\d+\.\d+$|\.\d+$","",p)
def wilson(k,n):
    if n==0:return(float('nan'),)*3
    p=k/n;z=1.96;d=1+z*z/n;c=(p+z*z/(2*n))/d;h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return p,max(0,c-h),min(1,c+h)
# tomato rank
tom_rank={};tom_chr={};chrg=collections.defaultdict(list)
for line in open(TOM_GFF):
    if "\tgene\t" not in line:continue
    f=line.split("\t");m=re.search(r"ID=gene:([^;]+)",f[8])
    if not m:continue
    chrg[f[0]].append((int(f[3]),strip(m.group(1))));tom_chr[strip(m.group(1))]=f[0]
for c in chrg:
    for i,(_,g) in enumerate(sorted(chrg[c])):tom_rank[g]=i
def parse_gff(gff):
    out={}
    for line in open(gff):
        if "\tgene\t" not in line:continue
        f=line.split("\t");a=f[8];g=re.search(r"ID=gene:([^;]+)",a);lab=re.search(r"sollyc4\.0_ID=([^;]+)",a)
        if g and lab:out[g.group(1)]=PL.ids_of(lab.group(1))   # list of identifiers
    return out
def load_diamond(path):
    best=collections.defaultdict(dict)
    for line in open(path):
        p=line.split("\t");qg=re.sub(r"\.\d+$","",re.sub(r"^mRNA:","",p[0]));tg=tgene(p[1])
        best[qg][tg]=max(best[qg].get(tg,0.0),float(p[2]))
    return best
def maxtpm(tpm):
    o={};fh=open(tpm);fh.readline()
    for line in fh:
        f=line.rstrip("\n").split(",")
        try:o[f[0]]=max(float(x) for x in f[1:])
        except:pass
    return o
# OG map (aeth)
og={}
with open(OG_TSV) as fh:
    fh.readline()
    for line in fh:
        f=line.rstrip("\n").split("\t");ogid=f[0]
        if len(f)>1:
            for g in f[1].split(","):
                g=g.strip()
                if g:og[strip(g)]=ogid
# aeth A5 classes
cls={};synp={};lab_t={}
for line in open(RES/"Table_A5_label_audit.tsv"):
    if line.startswith(("#","gene\t")):continue
    f=line.rstrip("\n").split("\t");cls[f[0]]=f[2];synp[f[0]]=f[4];lab_t[f[0]]=f[1]
genes=parse_gff(ROOT/"data/genomes/aethiopicum/Saethiopicum_genes.gff3")
dia=load_diamond(SC/"diamond_aethiopicum_vs_tomato.tsv")
mt=maxtpm(ROOT/"data/pangenome_expression/Saet3_TPM_counts.csv")
label_genes=PL.groups({g:dict(ids=l) for g,l in genes.items()})
PART_AE=PL.partners_from_collinearity(ROOT/"docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity",lambda x:x.startswith("Solaet3"))
def localdist(best_copy,label):
    if cls.get(best_copy) in ("DISCORDANT","CONCORDANT"):   # CONCORDANT = syntenic to another of its identifiers
        sp=synp[best_copy]
        if label in tom_rank and sp in tom_rank and tom_chr.get(label)==tom_chr.get(sp) and abs(tom_rank[label]-tom_rank[sp])<=10:return "LOCAL"
        return "DISTANT"
    return "UNRESOLVED"
def marginbin(m):
    return "<1%" if m<0.01 else ("1-5%" if m<0.05 else ">5%")
rows=[];mism=[]
for lab,gs in label_genes.items():
    if len(gs)<2:continue
    conc=PL.syntenic_copies(lab,gs,PART_AE)
    if len(conc)!=1:continue
    syn=conc[0];bits={g:dia.get(g,{}).get(lab,0.0) for g in gs};best=max(gs,key=lambda g:bits[g])
    bb=bits[best];bs=bits[syn];margin=(bb-bs)/bb if bb>0 else 0.0
    mis=best!=syn
    rec=dict(label=lab,syn=syn,best=best,bit_best=round(bb,1),bit_syn=round(bs,1),margin=round(margin,4),
             mismatch=mis,ld=localdist(best,lab) if mis else "n/a",mb=marginbin(margin) if mis else "n/a",
             best_silent=(mt.get(best,9)<1),syn_silent=(mt.get(syn,9)<1),
             same_og=(og.get(best)==og.get(syn) and og.get(best) is not None))
    rows.append(rec)
    if mis:mism.append(rec)
# (a)
margins=[r["margin"] for r in mism]
lt1=sum(1 for m in margins if m<0.01);lt5=sum(1 for m in margins if m<0.05)
import numpy as np
dist={ "n":len(margins),"min":round(min(margins),4),"median":round(float(np.median(margins)),4),
       "mean":round(float(np.mean(margins)),4),"max":round(max(margins),4),
       "frac_lt1pct":round(lt1/len(margins),3),"frac_lt5pct":round(lt5/len(margins),3)}
# (b) cross-tab
ct=collections.Counter((r["ld"],r["mb"]) for r in mism)
# (c) McNemar stratified
def mcnemar(sub):
    b=sum(1 for r in sub if r["best_silent"] and not r["syn_silent"])
    c=sum(1 for r in sub if r["syn_silent"] and not r["best_silent"])
    p=binomtest(min(b,c),b+c,0.5).pvalue if (b+c)>0 else None
    direction = "syntenic more silent" if c>b else ("best-hit more silent" if b>c else "tie")
    return dict(best_silent_only=b,syn_silent_only=c,p=p,direction=direction)
strat_ld={ld:mcnemar([r for r in mism if r["ld"]==ld]) for ld in ("LOCAL","DISTANT","UNRESOLVED")}
strat_mb={mb:mcnemar([r for r in mism if r["mb"]==mb]) for mb in ("<1%","1-5%",">5%")}
# (d)
same_og=sum(1 for r in mism if r["same_og"]);og_frac=round(same_og/len(mism),3)
# write table
with open(RES/"Table_A5c_margins.tsv","w") as fh:
    fh.write("# A5c margins (aethiopicum). margin=(best-syntenic bitscore)/best.\n")
    fh.write("label\tsyntenic\tbest_hit\tbit_best\tbit_syn\tmargin\tmismatch\tLOCAL_DISTANT\tmargin_bin\tbest_silent\tsyn_silent\tsame_orthogroup\n")
    for r in sorted(rows,key=lambda x:(not x["mismatch"],x["label"])):
        fh.write(f"{r['label']}\t{r['syn']}\t{r['best']}\t{r['bit_best']}\t{r['bit_syn']}\t{r['margin']}\t{r['mismatch']}\t{r['ld']}\t{r['mb']}\t{r['best_silent']}\t{r['syn_silent']}\t{r['same_og']}\n")
# (e) per-genome via MCScanX
def parse_coll(path,gcode):
    syn=collections.defaultdict(set);cur=False
    for line in open(path):
        m=re.match(r"## Alignment \d+:.* (\w+)&(\w+)",line)
        if m:cur=(m.group(1).startswith(gcode) and m.group(2).startswith("sl")) or (m.group(2).startswith(gcode) and m.group(1).startswith("sl"));continue
        if not cur:continue
        am=re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)",line)
        if not am:continue
        g1,g2=am.group(1),am.group(2)
        ae=g1 if g1.startswith("Sol") and not g1.startswith("Solyc") else (g2 if g2.startswith("Sol") and not g2.startswith("Solyc") else None)
        sl=g1 if g1.startswith("Solyc") else (g2 if g2.startswith("Solyc") else None)
        if ae and sl:syn[ae].add(strip(sl))
    return syn
GEN={"anguivi":("Sanguivi","ag"),"macrocarpon":("Smacrocarpon","mc"),"torvum":("Storvum","tv")}
per_genome={}
for gm,(pref,code) in GEN.items():
    coll=SC/f"mcx_{gm}/{gm}.collinearity"
    if not coll.exists():per_genome[gm]="MCScanX collinearity not ready";continue
    syn=parse_coll(coll,code)
    gg=parse_gff(ROOT/f"data/genomes/{gm}/{pref}_genes.gff3")
    dg=load_diamond(SC/f"diamond_{gm}_vs_tomato.tsv")
    lg=PL.groups({g:dict(ids=l) for g,l in gg.items()})
    nmis=tot=0;mg=[]
    for l,gs in lg.items():
        if len(gs)<2:continue
        conc=PL.syntenic_copies(l,gs,syn)
        if len(conc)!=1:continue
        tot+=1;s=conc[0];bits={g:dg.get(g,{}).get(l,0.0) for g in gs};b=max(gs,key=lambda g:bits[g])
        if b!=s:nmis+=1;mg.append((bits[b]-bits[s])/bits[b] if bits[b]>0 else 0)
    p,lo,hi=wilson(nmis,tot)
    per_genome[gm]=dict(n_labels=tot,n_mismatch=nmis,P_best_ne_syntenic=round(p,4),CI95=[round(lo,4),round(hi,4)],
                        margin_median=round(float(np.median(mg)),4) if mg else None,
                        frac_margin_lt5pct=round(sum(1 for m in mg if m<0.05)/len(mg),3) if mg else None)
out=dict(a_margin_mismatches=dist,b_crosstab_LD_x_marginbin={f"{k[0]}|{k[1]}":v for k,v in ct.items()},
         c_mcnemar_by_LD=strat_ld,c_mcnemar_by_marginbin=strat_mb,
         d_same_orthogroup=dict(mismatches=len(mism),same_OG=same_og,frac=og_frac),
         e_per_genome=per_genome)
json.dump(out,open(RES/"a5c_margins.json","w"),indent=2,default=str)
print("(a) mismatch margins:",dist)
print("(b) LOCAL/DISTANT x margin bin counts:",dict(collections.Counter(f"{k[0]}|{k[1]}" for k in [(r['ld'],r['mb']) for r in mism])))
print("(c) McNemar by LD:",{k:(v['best_silent_only'],v['syn_silent_only'],v['direction'],round(v['p'],4) if v['p'] else None) for k,v in strat_ld.items()})
print("    McNemar by margin:",{k:(v['best_silent_only'],v['syn_silent_only'],v['direction'],round(v['p'],4) if v['p'] else None) for k,v in strat_mb.items()})
print("(d) same orthogroup:",og_frac,f"({same_og}/{len(mism)})")
print("(e) per genome:",{k:(v if isinstance(v,str) else (v['P_best_ne_syntenic'],v['CI95'],f"n={v['n_labels']}")) for k,v in per_genome.items()})
