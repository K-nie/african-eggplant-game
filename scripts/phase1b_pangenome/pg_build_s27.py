#!/usr/bin/env python3
"""Build S27_Dataset.tsv from Table_A6_copy_choice.tsv (the 358 orthologous-block mismatches).
Adds the recent flag, omega 2-fold-difference flag, and gene-structure columns (intron counts, CDS-length
ratios vs tomato, which copy departs the tomato structure) computed with the same logic as A6 part (4),
applied to ALL 358 rows. NA where not estimable. No manuscript text.
2026-12-07: intron counts of S. aethiopicum copies now come from each gene's LONGEST isoform (largest total CDS
length) — the primary rule for structure_departs. The previous count (CDS records summed over all isoforms of the
gene; 2,729 S. aethiopicum genes have >1 isoform) is kept as sensitivity columns introns_*_summed and
structure_departs_summed. Tomato ITAG4.0 has one isoform per gene, so its count is unchanged."""
import csv,re,collections,pathlib
from Bio import SeqIO
ROOT=pathlib.Path(__file__).resolve().parents[2]
RES=ROOT/"results/phase1b_pangenome"
SC=ROOT/"results/phase1b_pangenome/_label_audit_inputs"   # inputs of the 2026-12-07 rebuild (see results/phase1b_pangenome/README_label_audit_fix.md)
S27=ROOT/"docs/manuscript/PLOS_supporting_datasets/S27_Dataset.tsv"
def tg(s): return re.sub(r"\.\d+\.\d+$|\.\d+$","",s)
def load(p,kf):
    d={}
    for r in SeqIO.parse(p,"fasta"):
        k=kf(r)
        if k and (k not in d or len(r.seq)>len(d[k])): d[k]=str(r.seq)
    return d
aek=lambda r:(re.search(r"gene=gene:([^ ]+)",r.description).group(1) if "gene=gene:" in r.description else None)
aecds=load(ROOT/"data/genomes/aethiopicum/Saethiopicum_cds.fasta",aek)
tcds=load(SC/"ITAG4.0_CDS.fasta",lambda r:tg(r.id))
def exon_counts(gff,tom=False):
    cnt=collections.Counter()
    for line in open(gff):
        if "\tCDS\t" not in line: continue
        m=re.search(r"Parent=mRNA:([^;\s]+)",line)
        if m: cnt[(tg(m.group(1)) if tom else re.sub(r"\.\d+$","",m.group(1)))]+=1
    return cnt
ae_ct=exon_counts(ROOT/"data/genomes/aethiopicum/Saethiopicum_genes.gff3")          # summed over isoforms (sensitivity)
def longest_isoform_counts(gff):
    n=collections.Counter(); ln=collections.Counter(); gene={}
    for line in open(gff):
        f=line.rstrip("\n").split("\t")
        if len(f)<9 or f[2]!="CDS": continue
        m=re.search(r"Parent=mRNA:([^;\s]+)",f[8])
        if not m: continue
        mid=m.group(1); n[mid]+=1; ln[mid]+=int(f[4])-int(f[3])+1; gene[mid]=re.sub(r"\.\d+$","",mid)
    best={}
    for mid,g in gene.items():
        if g not in best or ln[mid]>ln[best[g]] or (ln[mid]==ln[best[g]] and mid<best[g]): best[g]=mid
    return collections.Counter({g:n[mid] for g,mid in best.items()})
ae_ct_long=longest_isoform_counts(ROOT/"data/genomes/aethiopicum/Saethiopicum_genes.gff3")   # primary
tom_ct=exon_counts(ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff",tom=True)
def introns(ct,g): return (ct[g]-1 if ct.get(g,0)>0 else None)   # None = not estimable
# read Table_A6
rows=[l.rstrip("\n") for l in open(RES/"Table_A6_copy_choice.tsv") if not l.startswith("#")]
r=list(csv.reader(rows,delimiter="\t"));h=r[0]
def c(n): return h.index(n)
def num(v):
    try: return float(v)
    except: return None
def NA(v): return "NA" if v in ("","None","nan",None) else v
OUT=["label","best_hit_copy","syntenic_copy","Ks_between_copies","recent","fst_best","fst_syn","fst_outlier_flip",
     "omega_best","omega_syn","omega_2fold_diff","omega_gt1_flip","maxTPM_best","maxTPM_syn","silent_flip",
     "introns_best","introns_syn","introns_tomato","lenratio_best","lenratio_syn","structure_departs",
     "introns_best_summed","introns_syn_summed","structure_departs_summed"]
out=[]
for row in r[1:]:
    lab=row[c("label")]; best=row[c("best_hit")]; syn=row[c("syntenic")]
    ks=num(row[c("ks_copies")])
    recent="Y" if (ks is not None and ks<0.21) else "N"
    omb=num(row[c("om_best_tom")]); oms=num(row[c("om_syn_tom")])
    if omb is not None and oms is not None:
        o2="Y" if max(omb,oms)/max(min(omb,oms),1e-6)>2 else "N"
    else: o2="NA"
    ib=introns(ae_ct_long,best); isy=introns(ae_ct_long,syn); it=introns(tom_ct,lab)
    ibs=introns(ae_ct,best); isys=introns(ae_ct,syn)
    lrb=round(len(aecds[best])/len(tcds[lab]),3) if (best in aecds and lab in tcds) else "NA"
    lrs=round(len(aecds[syn])/len(tcds[lab]),3) if (syn in aecds and lab in tcds) else "NA"
    def departs(i_syn,i_best):
        if it is None: return "NA"
        sdep=(i_syn==0 and it>0) or (i_syn is not None and it>0 and i_syn<it/2)
        bdep=(i_best==0 and it>0) or (i_best is not None and it>0 and i_best<it/2)
        return "both" if (sdep and bdep) else ("syn" if sdep else ("best" if bdep else "neither"))
    dep=departs(isy,ib); deps=departs(isys,ibs)
    out.append([lab,best,syn,NA(row[c("ks_copies")]),recent,NA(row[c("fst_best")]),NA(row[c("fst_syn")]),
                row[c("fst_outlier_flip")],NA(row[c("om_best_tom")]),NA(row[c("om_syn_tom")]),o2,row[c("om>1_flip")],
                row[c("maxtpm_best")],row[c("maxtpm_syn")],row[c("silent_flip")],
                (ib if ib is not None else "NA"),(isy if isy is not None else "NA"),(it if it is not None else "NA"),
                lrb,lrs,dep,(ibs if ibs is not None else "NA"),(isys if isys is not None else "NA"),deps])
hdr=("# S27 Dataset. Consequences of copy choice. For each S. aethiopicum mismatch in an orthologous block, the Gilo-Shum FST, dN/dS against tomato, maximum TPM and gene structure of the best-hit and syntenic copies, with whether each result differs between them.\n"
"# Columns:\n"
"#   label — sollyc4.0_ID (labelled tomato gene)\n"
"#   best_hit_copy — DIAMOND best-hit S. aethiopicum copy to the labelled tomato protein\n"
"#   syntenic_copy — MCScanX-syntenic (CONCORDANT) S. aethiopicum copy\n"
"#   Ks_between_copies — synonymous divergence between the two copies (YN00); NA if not estimable\n"
"#   recent — Y if Ks_between_copies < 0.21 (recent duplicate), else N\n"
"#   fst_best / fst_syn — Gilo-Shum Bhatia/Hudson gene FST (gene body +/-2kb) of each copy; NA if unscorable\n"
"#   fst_outlier_flip — Y if the two copies differ in F_ST-outlier status (outlier = genome-wide 95th pct 0.337)\n"
"#   omega_best / omega_syn — pairwise dN/dS (YN00) of each copy vs the labelled tomato CDS; NA if dS outside 0.01-2\n"
"#   omega_2fold_diff — Y if omega_best and omega_syn differ more than 2-fold; NA if either not estimable\n"
"#   omega_gt1_flip — Y if exactly one copy has omega > 1\n"
"#   maxTPM_best / maxTPM_syn — maximum TPM of each copy across the S. aethiopicum SolPanGenomics libraries\n"
"#   silent_flip — Y if one copy is silent (max TPM < 1) and the other expressed\n"
"#   introns_best / introns_syn / introns_tomato — intron count (CDS exons - 1) of each copy's LONGEST isoform (largest total CDS length) and of the tomato gene; NA if no CDS model\n"
"#   lenratio_best / lenratio_syn — CDS-length ratio of each copy to the tomato gene; NA if a CDS is missing\n"
"#   structure_departs — which copy departs the tomato gene structure: a copy departs if the tomato gene has >=1 intron and the copy (longest isoform) has 0 introns or fewer than half the tomato count; best / syn / both / neither; NA if tomato structure not estimable; a copy with no CDS model does not depart\n"
"#   introns_best_summed / introns_syn_summed / structure_departs_summed — sensitivity: the same, with CDS records summed over all isoforms of the gene\n")
with open(S27,"w") as o:
    o.write(hdr); o.write("\t".join(OUT)+"\n")
    for row in out: o.write("\t".join(str(x) for x in row)+"\n")
print("wrote",len(out),"rows to S27")
dep=collections.Counter(row[OUT.index("structure_departs")] for row in out)
print("structure_departs:",dict(dep))
print("recent Y:",sum(1 for row in out if row[4]=="Y"))
