#!/usr/bin/env python3
"""A6 — does the copy choice change downstream results? Preregistered (A6, after A5d).
358 orthologous-block mismatches (best-hit != syntenic) in S. aethiopicum; control GAME4 (chr8 vs chr10).
(1) Gilo-Shum FST flip (outlier>=0.337); (2) dN/dS(YN) per copy vs tomato + vs anguivi; (3) expression flip;
(4) intron/structure for Ks<0.21 pairs; (5) named specialised-metabolism examples; (6) summary flip rates+CI+baseline.
Tools: Biopython 1.88 (YN00), scipy. Seed 20261115."""
import warnings; warnings.filterwarnings("ignore")
import re,csv,json,os,math,collections,random,pathlib
import sys; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pg_labels as PL
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from Bio.codonalign.codonseq import cal_dn_ds, CodonSeq
random.seed(20261115); np.random.seed(20261115)
ROOT=pathlib.Path(__file__).resolve().parents[2]; RES=ROOT/"results/phase1b_pangenome"
SC=ROOT/"results/phase1b_pangenome/_label_audit_inputs"   # inputs of the 2026-12-07 rebuild (see results/phase1b_pangenome/README_label_audit_fix.md)
aln=Align.PairwiseAligner(); aln.mode="global"; aln.open_gap_score=-11; aln.extend_gap_score=-1
aln.substitution_matrix=substitution_matrices.load("BLOSUM62")
strip=lambda s:re.sub(r"\.\d+$","",s); tg=lambda i:re.sub(r"\.\d+\.\d+$|\.\d+$","",i)
def load(p,kf):
    d={}
    for r in SeqIO.parse(p,"fasta"):
        k=kf(r)
        if k and (k not in d or len(r.seq)>len(d[k])): d[k]=str(r.seq)
    return d
aek=lambda r:(re.search(r"gene=gene:([^ ]+)",r.description).group(1) if "gene=gene:" in r.description else None)
aeprot=load(ROOT/"data/genomes/aethiopicum/Saethiopicum_proteins.fasta",aek)
aecds=load(ROOT/"data/genomes/aethiopicum/Saethiopicum_cds.fasta",aek)
anprot=load(ROOT/"data/genomes/anguivi/Sanguivi_proteins.fasta",aek)
ancds=load(ROOT/"data/genomes/anguivi/Sanguivi_cds.fasta",aek)
tprot=load(ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta",lambda r:tg(r.id))
tcds=load(SC/"ITAG4.0_CDS.fasta",lambda r:tg(r.id))
def dnds(p1,c1,p2,c2):
    if not(p1 and c1 and p2 and c2): return None,None,None
    try:
        a=aln.align(p1,p2)[0];A,B=str(a[0]),str(a[1]);ca=[];cb=[];i=j=0
        for x,y in zip(A,B):
            cx="---" if x=="-" else c1[i*3:i*3+3];cy="---" if y=="-" else c2[j*3:j*3+3]
            if x!="-":i+=1
            if y!="-":j+=1
            if len(cx)==3 and len(cy)==3: ca.append(cx);cb.append(cy)
        dn,ds=cal_dn_ds(CodonSeq("".join(ca)),CodonSeq("".join(cb)),method="YN00")
        if ds is None or ds!=ds or ds<=0.01 or ds>2: return dn,ds,None
        om=dn/ds if ds>0 else None
        return dn,ds,om
    except: return None,None,None
def ks_only(p1,c1,p2,c2):
    d=dnds(p1,c1,p2,c2); return d[1] if d else None
def wilson(k,n):
    if n==0: return (float('nan'),)*3
    p=k/n;z=1.96;d=1+z*z/n;c=(p+z*z/(2*n))/d;h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return p,max(0,c-h),min(1,c+h)
# block classes + gene->block
bcls={l.split("\t")[0]:l.split("\t")[3].strip() for l in open(RES/"Table_A5d_block_ks.tsv") if not l.startswith(("#","block\t"))}
g2b={};cur=None;cross=False
for line in open(ROOT/"docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity"):
    m=re.match(r"## Alignment (\d+):.* (\w+)&(\w+)",line)
    if m: cur=m.group(1);cross=(m.group(2).startswith("ae") and m.group(3).startswith("sl")) or (m.group(3).startswith("ae") and m.group(2).startswith("sl"));continue
    if not cross: continue
    am=re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)",line)
    if am:
        for g in (am.group(1),am.group(2)):
            if g.startswith("Solaet3"): g2b[g]=cur
ORTH=lambda g: bcls.get(g2b.get(g))=="ORTHOLOGOUS"
# Table_A5: class, label, FST, maxtpm
cls={};lab_t={};fst={};mt={}
for line in open(RES/"Table_A5_label_audit.tsv"):
    if line.startswith(("#","gene\t")): continue
    f=line.rstrip("\n").split("\t"); cls[f[0]]=f[2]; lab_t[f[0]]=f[1]
    try: fst[f[0]]=float(f[9])
    except: pass
    try: mt[f[0]]=float(f[8]) if f[8] else None
    except: mt[f[0]]=None
dia=collections.defaultdict(dict)
for line in open(SC/"diamond_aethiopicum_vs_tomato.tsv"):
    p=line.split("\t");qg=re.sub(r"\.\d+$","",re.sub(r"^mRNA:","",p[0]));t=tg(p[1]);dia[qg][t]=max(dia[qg].get(t,0.0),float(p[2]))
# anguivi label->copies + syntenic + best-hit
andia=collections.defaultdict(dict)
for line in open(SC/"diamond_anguivi_vs_tomato.tsv"):
    p=line.split("\t");qg=re.sub(r"\.\d+$","",re.sub(r"^mRNA:","",p[0]));t=tg(p[1]);andia[qg][t]=max(andia[qg].get(t,0.0),float(p[2]))
an_syn=collections.defaultdict(set)
curb=None;crb=False
for line in open(SC/"mcx_anguivi/anguivi.collinearity"):
    m=re.match(r"## Alignment \d+:.* (\w+)&(\w+)",line)
    if m: crb=(m.group(1).startswith("ag") and m.group(2).startswith("sl")) or (m.group(2).startswith("ag") and m.group(1).startswith("sl"));continue
    if not crb: continue
    am=re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)",line)
    if am:
        g1,g2=am.group(1),am.group(2)
        ae=g1 if (g1.startswith("Solang8")) else (g2 if g2.startswith("Solang8") else None)
        sl=g1 if g1.startswith("Solyc") else (g2 if g2.startswith("Solyc") else None)
        if ae and sl: an_syn[ae].add(tg(sl))
anlbl={}
for line in open(ROOT/"data/genomes/anguivi/Sanguivi_genes.gff3"):
    if "\tgene\t" not in line: continue
    f=line.split("\t"); g=re.search(r"ID=gene:([^;]+)",f[8]); l=re.search(r"sollyc4\.0_ID=([^;]+)",f[8])
    if g and l: anlbl[g.group(1)]=PL.ids_of(l.group(1))
an_lg=PL.groups({g:dict(ids=l) for g,l in anlbl.items()})
def an_syntenic(lab):
    for g in an_lg.get(lab,[]):
        if lab in an_syn.get(g,set()): return g
    return None
def an_besthit(lab):
    gs=an_lg.get(lab,[])
    return max(gs,key=lambda g:andia.get(g,{}).get(lab,0.0)) if gs else None
# intron counts (exons per gene) from GFF
def exon_counts(gff):
    cnt=collections.Counter()
    for line in open(gff):
        if "\tCDS\t" not in line: continue
        m=re.search(r"Parent=mRNA:([^;\s]+)",line)
        if m: cnt[re.sub(r"\.\d+$","",m.group(1))]+=1
    return cnt
ae_cds_ct=exon_counts(ROOT/"data/genomes/aethiopicum/Saethiopicum_genes.gff3")
tom_cds_ct=collections.Counter()
for line in open(ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff"):
    if "\tCDS\t" not in line: continue
    m=re.search(r"Parent=mRNA:([^;\s]+)",line)
    if m: tom_cds_ct[tg(m.group(1))]+=1
# tomato functional descriptions (gene->Note)
tom_note={}
for line in open(ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff"):
    if "\tmRNA\t" not in line: continue
    m=re.search(r"ID=mRNA:([^;]+)",line); n=re.search(r"Note=([^;]+)",line)
    if m and n:
        g=tg(m.group(1))
        if g not in tom_note: tom_note[g]=n.group(1)
# SNP counts
snpc=json.load(open(RES/"per_gene_snpcount.json")) if (RES/"per_gene_snpcount.json").exists() else {}

# ---- build the 358 mismatch pairs ----
lg=PL.groups({g:dict(ids=PL.ids_of(l)) for g,l in lab_t.items()})
PART_AE=PL.partners_from_collinearity(ROOT/"docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity",lambda x:x.startswith("Solaet3"))
pairs=[]
for l,gs in lg.items():
    if len(gs)<2: continue
    conc=PL.syntenic_copies(l,gs,PART_AE)
    if len(conc)!=1: continue
    syn=conc[0]
    if not ORTH(syn): continue
    bits={g:dia.get(g,{}).get(l,0.0) for g in gs}; best=max(gs,key=lambda g:bits[g])
    if best==syn: continue
    k=ks_only(aeprot.get(best),aecds.get(best),aeprot.get(syn),aecds.get(syn))
    pairs.append(dict(label=l,best=best,syn=syn,ks=k))
N=len(pairs)
OUT=0.337
def outlier(g): return g in fst and fst[g]>=OUT
# (1) FST flip
f_flip=[p for p in pairs if (best:=p["best"]) and (syn:=p["syn"]) and (fst.get(best) is not None) and (fst.get(syn) is not None) and (outlier(best)!=outlier(syn))]
f_both=[p for p in pairs if fst.get(p["best"]) is not None and fst.get(p["syn"]) is not None]
fst_flip_rate,fl,fh=wilson(len(f_flip),len(f_both))
dfst=[abs(fst[p["best"]]-fst[p["syn"]]) for p in f_both]
# empirical baseline: 10000 random gene pairs matched on SNP count
allg=[g for g in fst if g in snpc]
bybin=collections.defaultdict(list)
def binf(n): return int(np.log2(n+1))
for g in allg: bybin[binf(snpc.get(g,0))].append(g)
flips=0; done=0
rng=np.random.default_rng(20261115)
genepool=allg
for _ in range(10000):
    g1=random.choice(genepool); b=binf(snpc.get(g1,0)); pool=bybin.get(b,genepool)
    g2=random.choice(pool)
    if g1==g2: continue
    done+=1
    if outlier(g1)!=outlier(g2): flips+=1
emp_base=flips/done if done else None
# (2) dN/dS per copy vs tomato + vs anguivi
om2=[]
for p in pairs:
    lab=p["label"]
    ob=dnds(aeprot.get(p["best"]),aecds.get(p["best"]),tprot.get(lab),tcds.get(lab))[2]
    os=dnds(aeprot.get(p["syn"]),aecds.get(p["syn"]),tprot.get(lab),tcds.get(lab))[2]
    ansyn=an_syntenic(lab); anbest=an_besthit(lab)
    oab=dnds(aeprot.get(p["best"]),aecds.get(p["best"]),anprot.get(anbest),ancds.get(anbest))[2] if anbest else None
    oas=dnds(aeprot.get(p["syn"]),aecds.get(p["syn"]),anprot.get(ansyn),ancds.get(ansyn))[2] if ansyn else None
    p.update(om_best_tom=ob,om_syn_tom=os,om_best_ang=oab,om_syn_ang=oas)
    om2.append(p)
# vs tomato
bt=[p for p in pairs if p["om_best_tom"] is not None and p["om_syn_tom"] is not None]
tom_2fold=sum(1 for p in bt if max(p["om_best_tom"],p["om_syn_tom"])/max(min(p["om_best_tom"],p["om_syn_tom"]),1e-6)>2)
tom_excl1=sum(1 for p in bt if (p["om_best_tom"]>1)!=(p["om_syn_tom"]>1))
# vs anguivi
ba=[p for p in pairs if p["om_best_ang"] is not None and p["om_syn_ang"] is not None]
ang_2fold=sum(1 for p in ba if max(p["om_best_ang"],p["om_syn_ang"])/max(min(p["om_best_ang"],p["om_syn_ang"]),1e-6)>2)
ang_excl1=sum(1 for p in ba if (p["om_best_ang"]>1)!=(p["om_syn_ang"]>1))
# omega>1 flip (either comparison, vs tomato): exactly one copy omega>1
om_flip_rate,ol,oh=wilson(tom_excl1,len(bt))
# (3) expression flip
e_both=[p for p in pairs if mt.get(p["best"]) is not None and mt.get(p["syn"]) is not None]
e_flip=[p for p in e_both if (mt[p["best"]]<1)!=(mt[p["syn"]]<1)]
exp_flip_rate,el,eh=wilson(len(e_flip),len(e_both))
expr_pairs=[p for p in e_both if mt[p["best"]]>=1 and mt[p["syn"]]>=1]
tpm_fold=[max(mt[p["best"]],mt[p["syn"]])/max(min(mt[p["best"]],mt[p["syn"]]),1e-6) for p in expr_pairs]
# (4) Ks<0.21 structure
recent=[p for p in pairs if p["ks"] is not None and p["ks"]<0.21]
def introns(ct,g): return max(ct.get(g,0)-1,0)
def intronless(ct,g): return ct.get(g,0)<=1
struct=[]; syn_departs=0; best_departs=0; both_dep=0; have=0
for p in recent:
    lab=p["label"]; ti=introns(tom_cds_ct,lab)
    bi=introns(ae_cds_ct,p["best"]); si=introns(ae_cds_ct,p["syn"])
    if tom_cds_ct.get(lab,0)==0: continue
    have+=1
    sdep=(si==0 and ti>0) or (ti>0 and si<ti/2)   # syntenic lost/strongly reduced introns
    bdep=(bi==0 and ti>0) or (ti>0 and bi<ti/2)
    if sdep and not bdep: syn_departs+=1
    elif bdep and not sdep: best_departs+=1
    elif sdep and bdep: both_dep+=1
    struct.append(dict(label=lab,best=p["best"],syn=p["syn"],tom_introns=ti,best_introns=bi,syn_introns=si,
                       syn_intronless=intronless(ae_cds_ct,p["syn"]),best_intronless=intronless(ae_cds_ct,p["best"]),
                       cds_ratio_best=round(len(aecds.get(p["best"],""))/max(len(tcds.get(lab,"x")),1),3),
                       cds_ratio_syn=round(len(aecds.get(p["syn"],""))/max(len(tcds.get(lab,"x")),1),3)))
# (5) named examples
SPEC=re.compile(r"cytochrome P450|UDP-?glyco|glycosyltransferase|UGT|terpene synthase|BAHD|acyltransferase|dioxygenase|methyltransferase|CYP",re.I)
named=[]
for p in pairs:
    note=tom_note.get(p["label"],"")
    if SPEC.search(note):
        named.append((p["label"],note[:60],
                      "FSToutlier_flip" if (fst.get(p["best"]) is not None and fst.get(p["syn"]) is not None and outlier(p["best"])!=outlier(p["syn"])) else "no",
                      "om>1_flip" if (p["om_best_tom"] is not None and p["om_syn_tom"] is not None and (p["om_best_tom"]>1)!=(p["om_syn_tom"]>1)) else "no",
                      "silent_flip" if (mt.get(p["best"]) is not None and mt.get(p["syn"]) is not None and (mt[p["best"]]<1)!=(mt[p["syn"]]<1)) else "no"))
# control GAME4
g4=next((p for p in pairs if p["label"]=="Solyc12g006460"),None)
# ---- write ----
with open(RES/"Table_A6_copy_choice.tsv","w") as ofh:
    ofh.write("# A6 copy-choice: 358 orthologous-block mismatches (best-hit vs syntenic copy). Does copy choice flip a downstream call?\n")
    ofh.write("label\tbest_hit\tsyntenic\tks_copies\tfst_best\tfst_syn\tfst_outlier_flip\tom_best_tom\tom_syn_tom\tom>1_flip\tmaxtpm_best\tmaxtpm_syn\tsilent_flip\n")
    for p in sorted(pairs,key=lambda x:x["label"]):
        ff="Y" if (fst.get(p["best"]) is not None and fst.get(p["syn"]) is not None and outlier(p["best"])!=outlier(p["syn"])) else ("N" if fst.get(p["best"]) is not None and fst.get(p["syn"]) is not None else "NA")
        of="Y" if (p["om_best_tom"] is not None and p["om_syn_tom"] is not None and (p["om_best_tom"]>1)!=(p["om_syn_tom"]>1)) else "N"
        sf="Y" if (mt.get(p["best"]) is not None and mt.get(p["syn"]) is not None and (mt[p["best"]]<1)!=(mt[p["syn"]]<1)) else "N"
        ofh.write(f"{p['label']}\t{p['best']}\t{p['syn']}\t{p['ks'] if p['ks'] else ''}\t{fst.get(p['best'])}\t{fst.get(p['syn'])}\t{ff}\t{p['om_best_tom']}\t{p['om_syn_tom']}\t{of}\t{mt.get(p['best'])}\t{mt.get(p['syn'])}\t{sf}\n")
out=dict(n_pairs=N,
 fst=dict(flip=len(f_flip),n=len(f_both),flip_rate=round(fst_flip_rate,4),CI=[round(fl,4),round(fh,4)],
          baseline_analytic=0.095,baseline_empirical=round(emp_base,4) if emp_base else None,
          median_abs_dFST=round(float(np.median(dfst)),4) if dfst else None),
 omega=dict(vs_tomato=dict(n=len(bt),two_fold=tom_2fold,exactly_one_gt1=tom_excl1,flip_rate=round(om_flip_rate,4),CI=[round(ol,4),round(oh,4)]),
            vs_anguivi=dict(n=len(ba),two_fold=ang_2fold,exactly_one_gt1=ang_excl1)),
 expression=dict(flip=len(e_flip),n=len(e_both),flip_rate=round(exp_flip_rate,4),CI=[round(el,4),round(eh,4)],
                 both_expr_median_tpm_fold=round(float(np.median(tpm_fold)),2) if tpm_fold else None),
 recent_structure=dict(n=have,syn_departs_tomato=syn_departs,best_departs_tomato=best_departs,both=both_dep),
 control_GAME4=dict(best=g4["best"],syn=g4["syn"],fst_best=fst.get(g4["best"]),fst_syn=fst.get(g4["syn"]),
     fst_flip=outlier(g4["best"])!=outlier(g4["syn"]),om_best=g4["om_best_tom"],om_syn=g4["om_syn_tom"],
     silent_best=mt.get(g4["best"])<1 if mt.get(g4["best"]) is not None else None,silent_syn=mt.get(g4["syn"])<1 if mt.get(g4["syn"]) is not None else None) if g4 else None,
 named_examples=named[:40],
 summary=dict(FST_outlier=dict(flip=round(fst_flip_rate,4),CI=[round(fl,4),round(fh,4)],baseline=round(emp_base,4) if emp_base else 0.095),
              omega_gt1=dict(flip=round(om_flip_rate,4),CI=[round(ol,4),round(oh,4)],baseline=0.095),
              silent=dict(flip=round(exp_flip_rate,4),CI=[round(el,4),round(eh,4)],baseline=0.095)))
json.dump(out,open(RES/"a6_copy_choice.json","w"),indent=2,default=str)
print("=== A6 ===")
print(f"pairs {N}")
print(f"(1) FST outlier flip: {len(f_flip)}/{len(f_both)} = {fst_flip_rate:.3f} CI[{fl:.3f},{fh:.3f}]; baseline analytic 0.095, empirical {emp_base:.3f}; median |dFST| {out['fst']['median_abs_dFST']}")
print(f"(2) omega vs tomato: n={len(bt)}, >2-fold {tom_2fold}, exactly-one>1 {tom_excl1} (flip {om_flip_rate:.3f} CI[{ol:.3f},{oh:.3f}]); vs anguivi n={len(ba)}, >2-fold {ang_2fold}, exactly-one>1 {ang_excl1}")
print(f"(3) expression flip: {len(e_flip)}/{len(e_both)} = {exp_flip_rate:.3f} CI[{el:.3f},{eh:.3f}]; both-expr median TPM fold {out['expression']['both_expr_median_tpm_fold']}")
print(f"(4) recent (Ks<0.21) n={have}: syntenic departs tomato structure {syn_departs}, best departs {best_departs}, both {both_dep}")
print(f"(5) named specialised examples: {len(named)}")
print(f"control GAME4: {out['control_GAME4']}")
