#!/usr/bin/env python3
"""Item-3 robustness recompute: redefine the A5b 'full-length' flag using hmmsearch against Pfam-A with
gathering thresholds (--cut_ga) and >=80% HMM coverage (the S20/script-77 domain-complete criterion),
INSTEAD of the GFF Pfam-tag presence used in pg_a5b_label_choice.py. Rerun the A5b (c) H2 full-length-
restricted Fisher test and the CMH stratified by full-length under BOTH definitions and report whether the
conclusion changes. Helpers copied verbatim from pg_a5b_label_choice.py so the two agree bar the flag.
HMMER 3.4 hmmsearch --cut_ga vs Pfam-A (current release). No manuscript text."""
import re,math,collections,pathlib,json
from scipy.stats import fisher_exact,norm
ROOT=pathlib.Path(__file__).resolve().parents[2]
RES=ROOT/"results/phase1b_pangenome"
SC=ROOT/"results/phase1b_pangenome/_label_audit_inputs"   # inputs of the 2026-12-07 rebuild (see results/phase1b_pangenome/README_label_audit_fix.md)
TOM_PROT=ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta"
AE_GFF=ROOT/"data/genomes/aethiopicum/Saethiopicum_genes.gff3"
AE_FA=ROOT/"data/genomes/aethiopicum/Saethiopicum_proteins.fasta"
AE_TPM=ROOT/"data/pangenome_expression/Saet3_TPM_counts.csv"
DOMTBL=SC/"a5b_dc_pfam_search.domtbl"
strip=lambda s:re.sub(r"\.\d+$","",s)
def tgene(p): return re.sub(r"\.\d+\.\d+$|\.\d+$","",p)
def prot_lengths(fa,keyfn):
    L={};gid=None;n=0
    for line in open(fa):
        if line.startswith(">"): gid=keyfn(line);n=0
        else:
            n+=len(line.strip())
            if gid: L[gid]=max(L.get(gid,0),n)
    return L
def prot_len_gene(fa):
    return prot_lengths(fa, lambda h: re.sub(r"\.\d+$","", re.sub(r"^mRNA:","",h[1:].split()[0]).split("gene=gene:")[-1] if "gene=gene:" in h else re.sub(r"^mRNA:","",h[1:].split()[0])))
def parse_gff(gff):
    genes={}
    for line in open(gff):
        if "\tgene\t" not in line: continue
        f=line.split("\t");a=f[8]
        g=re.search(r"ID=gene:([^;]+)",a);lab=re.search(r"sollyc4\.0_ID=([^;]+)",a)
        if not g or not lab: continue
        genes[g.group(1)]=dict(label=strip(lab.group(1)),pfam=set(re.findall(r"Pfam:(PF\d+)",a)))
    return genes
def maxtpm(tpm):
    out={}
    with open(tpm) as fh:
        fh.readline()
        for line in fh:
            f=line.rstrip("\n").split(",")
            try: out[f[0]]=max(float(x) for x in f[1:])
            except: pass
    return out
tom_len=prot_lengths(TOM_PROT, lambda h: tgene(h[1:].split()[0]))
plen_ae=prot_len_gene(AE_FA)
genes_ae=parse_gff(AE_GFF)
mt_ae=maxtpm(AE_TPM)
cls_ae={};lab_ae={}
for line in open(RES/"Table_A5_label_audit.tsv"):
    if line.startswith(("#","gene\t")): continue
    f=line.rstrip("\n").split("\t");cls_ae[f[0]]=f[2]
    ids=[x.strip() for x in f[1].split(",")]          # reference identifier: the matched syntenic
    lab_ae[f[0]]=f[4] if f[4] in ids else ids[0]       # identifier if any, else the first listed
# hmmsearch domtbl: col1=target(sequence) col6=qlen(HMM length) col16/17=hmm coord from/to
best_cov=collections.defaultdict(float);n_dom=0
for line in open(DOMTBL):
    if line.startswith("#"): continue
    f=line.split()
    if len(f)<17: continue
    seq=f[0];qlen=int(f[5]);hf=int(f[15]);ht=int(f[16]);n_dom+=1
    cov=(ht-hf+1)/qlen
    if cov>best_cov[seq]: best_cov[seq]=cov
def full_gff(g):
    lab=lab_ae.get(g)
    return lab is not None and plen_ae.get(g,0)>=0.8*tom_len.get(lab,1e9) and len(genes_ae.get(g,{}).get("pfam",set()))>0
def full_hmm(g):
    lab=lab_ae.get(g)
    return lab is not None and plen_ae.get(g,0)>=0.8*tom_len.get(lab,1e9) and best_cov.get(g,0.0)>=0.80
def silent(g): return g in mt_ae and mt_ae[g]<1
def h2_cmh(full):
    D=[g for g in cls_ae if cls_ae[g]=="DISCORDANT" and g in mt_ae and full(g)]
    C=[g for g in cls_ae if cls_ae[g]=="CONCORDANT" and g in mt_ae and full(g)]
    a=sum(silent(g) for g in D);b=len(D)-a;c=sum(silent(g) for g in C);d=len(C)-c
    orr,p=fisher_exact([[a,b],[c,d]])
    def stratum(sub):
        DD=[g for g in cls_ae if cls_ae[g]=="DISCORDANT" and g in mt_ae and full(g)==sub]
        CC=[g for g in cls_ae if cls_ae[g]=="CONCORDANT" and g in mt_ae and full(g)==sub]
        x=sum(silent(g) for g in DD);y=len(DD)-x;z=sum(silent(g) for g in CC);w=len(CC)-z
        return x,y,z,w
    tables=[stratum(True),stratum(False)]
    num=sum(x*w/(x+y+z+w) for (x,y,z,w) in tables if (x+y+z+w)>0)
    den=sum(y*z/(x+y+z+w) for (x,y,z,w) in tables if (x+y+z+w)>0)
    cmh_or=num/den if den>0 else float("nan")
    R=sum((x+y)*(x+z)/(x+y+z+w) for (x,y,z,w) in tables if (x+y+z+w)>0)
    A=sum(x for (x,y,z,w) in tables)
    V=sum((x+y)*(z+w)*(x+z)*(y+w)/((x+y+z+w)**2*(x+y+z+w-1)) for (x,y,z,w) in tables if (x+y+z+w)>1)
    cmh_chi=(abs(A-R)-0.5)**2/V if V>0 else float("nan")
    cmh_p=2*(1-norm.cdf(math.sqrt(cmh_chi))) if cmh_chi==cmh_chi else None
    return dict(n_full_D=len(D),n_full_C=len(C),table_silent=[a,b,c,d],fisher_OR=round(orr,3),fisher_p=p,
                cmh_OR=round(cmh_or,3),cmh_chi2=round(cmh_chi,3),cmh_p=cmh_p)
gff=h2_cmh(full_gff);hmm=h2_cmh(full_hmm)
# flip accounting among D+C genes
dc=[g for g in cls_ae if cls_ae[g] in ("DISCORDANT","CONCORDANT") and g in mt_ae]
promote=[g for g in dc if (not full_gff(g)) and full_hmm(g)]   # GFF not-full -> hmm full
demote =[g for g in dc if full_gff(g) and (not full_hmm(g))]   # GFF full -> hmm not-full
# GAME4 copies. The chr8 best-hit copy is class UNRESOLVED, so it is NOT in the D+C scan set;
# both GAME4 copies are scanned separately (game4_copies.domtbl, hmmscan --cut_ga) for the report.
g4={"chr10_syntenic":"Solaet3_10g021600","chr8_besthit":"Solaet3_08g005700"}
g4cov=collections.defaultdict(float)
G4DOM=SC/"game4_copies.domtbl"
if G4DOM.exists():
    for line in open(G4DOM):            # hmmscan domtbl: col3=tlen(HMM len) col4=query(seq) col16/17=hmm from/to
        if line.startswith("#"): continue
        f=line.split()
        if len(f)<17: continue
        hmmlen=int(f[2]);seq=f[3];hf=int(f[15]);ht=int(f[16]);cov=(ht-hf+1)/hmmlen
        if cov>g4cov[seq]: g4cov[seq]=cov
def full_hmm_cov(g,cov):
    lab=lab_ae.get(g)
    return lab is not None and plen_ae.get(g,0)>=0.8*tom_len.get(lab,1e9) and cov>=0.80
g4rep={}
for k,g in g4.items():
    cov=round(g4cov.get(g,best_cov.get(g,0.0)),3)
    g4rep[k]=dict(gene=g,len=plen_ae.get(g),class_=cls_ae.get(g,"UNRESOLVED/absent"),
                  gff_pfam=sorted(genes_ae.get(g,{}).get("pfam",set())),
                  hmm_best_cov=cov,full_gff=full_gff(g),full_hmm=full_hmm_cov(g,cov),label=lab_ae.get(g))
out=dict(domtbl_domains=n_dom,genes_with_any_domain=len(best_cov),
         n_DC_in_expr=len(dc),full_gff_count=sum(1 for g in dc if full_gff(g)),full_hmm_count=sum(1 for g in dc if full_hmm(g)),
         promote_gff_notfull_to_hmm_full=len(promote),demote_gff_full_to_hmm_notfull=len(demote),
         H2_fulllength_restricted=dict(gff_pfam_tag=gff,hmm_cov80=hmm),GAME4=g4rep)
json.dump(out,open(RES/"a5b_fulllen_hmm.json","w"),indent=2)
print(json.dumps(out,indent=2))
