#!/usr/bin/env python3
"""
A5b (Gate A5b) — label-choice mechanism of the sollyc4.0_ID discordance. Preregistered (A5b, designed after A5).
(a) split DISCORDANT into LOCAL (+/-10 tomato genes of the label) vs DISTANT.
(b) for every sollyc4.0_ID on >=2 aeth genes with EXACTLY ONE CONCORDANT copy: is the DIAMOND best-hit copy the
    syntenic (CONCORDANT) copy? P(best != syntenic)+Wilson CI; McNemar silence(best-hit vs syntenic); full-length.
    Control: GAME4 (Solyc12g006460) with chr8 non-syntenic -> is chr8 the best hit?
(c) H2 restricted to full-length + CMH stratified by full-length.
(d) repeat (b) for anguivi/macrocarpon/torvum.
Tools: DIAMOND blastp (eggplant-phase1) + python/scipy. Seed 20261115 (deterministic). No manuscript text.
"""
import re, csv, json, os, math, collections, pathlib
from scipy.stats import fisher_exact, binomtest, norm
import sys; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pg_labels as PL

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results/phase1b_pangenome"
SC=ROOT/"results/phase1b_pangenome/_label_audit_inputs"   # inputs of the 2026-12-07 rebuild (see results/phase1b_pangenome/README_label_audit_fix.md)
TOM_GFF = ROOT / "data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff"
TOM_PROT = ROOT / "data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta"
GENOMES = {"aethiopicum": ("data/genomes/aethiopicum/Saethiopicum_genes.gff3",
                           "data/genomes/aethiopicum/Saethiopicum_proteins.fasta",
                           "data/pangenome_expression/Saet3_TPM_counts.csv"),
           "anguivi": ("data/genomes/anguivi/Sanguivi_genes.gff3", "data/genomes/anguivi/Sanguivi_proteins.fasta",
                       "data/pangenome_expression/Sang8_TPM_counts.csv"),
           "macrocarpon": ("data/genomes/macrocarpon/Smacrocarpon_genes.gff3",
                           "data/genomes/macrocarpon/Smacrocarpon_proteins.fasta",
                           "data/pangenome_expression/Smac3_TPM_counts.csv"),
           "torvum": ("data/genomes/torvum/Storvum_genes.gff3", "data/genomes/torvum/Storvum_proteins.fasta",
                      "data/pangenome_expression/Stor1_TPM_counts.csv")}
strip = lambda s: re.sub(r"\.\d+$", "", s)
def tgene(p): return re.sub(r"\.\d+\.\d+$|\.\d+$", "", p)   # Solyc02g065670.3.1 -> Solyc02g065670

# tomato gene order (rank per chr) + max protein length per tomato gene
tom_rank = {}; tom_chr = {}
chr_genes = collections.defaultdict(list)
for line in open(TOM_GFF):
    if "\tgene\t" not in line: continue
    f = line.split("\t"); m = re.search(r"ID=gene:([^;]+)", f[8])
    if not m: continue
    g = strip(m.group(1)); chr_genes[f[0]].append((int(f[3]), g)); tom_chr[g] = f[0]
for c in chr_genes:
    for i, (_, g) in enumerate(sorted(chr_genes[c])): tom_rank[g] = i
def prot_lengths(fa, keyfn):
    L = {}; gid = None; n = 0
    for line in open(fa):
        if line.startswith(">"):
            gid = keyfn(line); n = 0
        else:
            n += len(line.strip());
            if gid: L[gid] = max(L.get(gid, 0), n)
    return L
tom_len = prot_lengths(TOM_PROT, lambda h: tgene(h[1:].split()[0]))

def wilson(k, n):
    if n == 0: return (float("nan"),)*3
    p = k/n; z = 1.96; d = 1+z*z/n
    c = (p+z*z/(2*n))/d; h = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return p, max(0, c-h), min(1, c+h)

def parse_gff(gff):
    genes = {}
    for line in open(gff):
        if "\tgene\t" not in line: continue
        f = line.split("\t"); a = f[8]
        g = re.search(r"ID=gene:([^;]+)", a); lab = re.search(r"sollyc4\.0_ID=([^;]+)", a)
        if not g or not lab: continue
        ids = PL.ids_of(lab.group(1))
        genes[g.group(1)] = dict(label=", ".join(ids), ids=ids, pfam=set(re.findall(r"Pfam:(PF\d+)", a)))
    return genes

def load_diamond(path):
    best = collections.defaultdict(dict)   # aeth_gene -> {tom_gene: max_bitscore}
    for line in open(path):
        q, s, bit = line.split("\t")[:3]
        qg = strip(re.sub(r"^mRNA:", "", q)); tg = tgene(s)
        qg = re.sub(r"\.\d+$", "", qg)
        best[qg][tg] = max(best[qg].get(tg, 0.0), float(bit))
    return best

def maxtpm(tpm):
    out = {}
    with open(tpm) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split(",");
            try: out[f[0]] = max(float(x) for x in f[1:])
            except: pass
    return out

def prot_len_gene(fa):
    return prot_lengths(fa, lambda h: re.sub(r"\.\d+$","", re.sub(r"^mRNA:","", h[1:].split()[0]).split("gene=gene:")[-1] if "gene=gene:" in h else re.sub(r"^mRNA:","",h[1:].split()[0])))

# ---- A5 classes for aethiopicum (from Table_A5) ----
cls_ae = {}; synp_ae = {}
for line in open(RES/"Table_A5_label_audit.tsv"):
    if line.startswith(("#","gene\t")): continue
    f = line.rstrip("\n").split("\t"); cls_ae[f[0]] = f[2]; synp_ae[f[0]] = f[4]

def run_label_choice(genome, partners=None):
    gff, fa, tpm = GENOMES[genome]
    genes = parse_gff(gff); dia = load_diamond(SC/f"diamond_{genome}_vs_tomato.tsv")
    mt = maxtpm(tpm); plen = prot_len_gene(fa)
    label_genes = PL.groups(genes)      # identifier -> genes (multi-identifier genes in every group)
    # classification for non-aeth genomes: CONCORDANT if syntenic == label else needs synteny (we only have aeth synteny);
    # for (d) we approximate "syntenic/CONCORDANT copy" by the aeth-derived class is unavailable -> use DIAMOND reciprocity
    # is not synteny. So (d) is reported as DIAMOND best-hit-vs-label agreement only (documented limitation).
    rows = []; mism = 0; tot = 0; mcn_b = mcn_c = 0
    fulllen = lambda g, lab: (plen.get(g,0) >= 0.8*tom_len.get(lab,1e9)) and (len(genes[g]["pfam"])>0)
    ctrl = None
    for lab, gs in label_genes.items():
        if len(gs) < 2: continue
        if partners is not None:
            conc = PL.syntenic_copies(lab, gs, partners)
            if len(conc) != 1: continue
            syn = conc[0]
        else:
            # no synteny for this genome: skip the syntenic-based test, only used in (d)
            continue
        tot += 1
        bits = {g: dia.get(g,{}).get(lab, 0.0) for g in gs}
        best = max(gs, key=lambda g: bits[g])
        is_mismatch = (best != syn)
        if is_mismatch:
            mism += 1
            sb = mt.get(best); ss = mt.get(syn)
            if sb is not None and ss is not None:
                bsil = sb < 1; ssil = ss < 1
                if bsil and not ssil: mcn_b += 1
                elif ssil and not bsil: mcn_c += 1
        rows.append(dict(label=lab, copies=";".join(gs), syntenic=syn, best_hit=best,
                         bit_syn=round(bits[syn],1), bit_best=round(bits[best],1), mismatch=is_mismatch,
                         best_silent=mt.get(best), syn_silent=mt.get(syn),
                         best_fulllen=fulllen(best,lab), syn_fulllen=fulllen(syn,lab)))
        if lab == "Solyc12g006460": ctrl = rows[-1]
    p, lo, hi = wilson(mism, tot)
    mcn_p = binomtest(min(mcn_b,mcn_c), mcn_b+mcn_c, 0.5).pvalue if (mcn_b+mcn_c)>0 else None
    return dict(genome=genome, n_labels=tot, n_mismatch=mism, P_best_ne_syntenic=round(p,4),
                CI95=[round(lo,4),round(hi,4)], mcnemar=dict(best_silent_syn_not=mcn_b, syn_silent_best_not=mcn_c, p=mcn_p),
                control_GAME4=ctrl), rows

# ---- (b)+control for aethiopicum ----
PART_AE = PL.partners_from_collinearity(ROOT/"docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity",
                                        lambda x: x.startswith("Solaet3"))
res_ae, rows_ae = run_label_choice("aethiopicum", PART_AE)

# ---- (a) LOCAL vs DISTANT for DISCORDANT aeth genes ----
loc = dist = nochr = 0
for g, c in cls_ae.items():
    if c != "DISCORDANT": continue
    lab = None
    # label from Table_A5 (second col) — reparse
# reparse label from Table_A5 for discordant
lab_ae = {}
for line in open(RES/"Table_A5_label_audit.tsv"):
    if line.startswith(("#","gene\t")): continue
    f=line.rstrip("\n").split("\t"); lab_ae[f[0]]=f[1]
loc=dist=nochr=0
for g,c in cls_ae.items():
    if c!="DISCORDANT": continue
    syn=synp_ae[g]; labs=[x.strip() for x in lab_ae[g].split(",")]
    same=[l for l in labs if l in tom_rank and syn in tom_rank and tom_chr.get(l)==tom_chr.get(syn)]
    if same:
        if min(abs(tom_rank[l]-tom_rank[syn]) for l in same)<=10: loc+=1
        else: dist+=1
    else: nochr+=1   # different chromosome or unranked
# different chr counts as DISTANT per spec
dist += nochr

# ---- (c) H2 full-length + CMH ----
mt_ae = maxtpm(GENOMES["aethiopicum"][2]); plen_ae = prot_len_gene(GENOMES["aethiopicum"][1])
genes_ae = parse_gff(GENOMES["aethiopicum"][0])
def full(g):
    lab=PL.ref_identifier(genes_ae[g]["ids"], PART_AE.get(g)) if g in genes_ae else None
    return lab is not None and plen_ae.get(g,0)>=0.8*tom_len.get(lab,1e9) and len(genes_ae.get(g,{}).get("pfam",set()))>0
def silent(g): return g in mt_ae and mt_ae[g]<1
# full-length-only H2
D=[g for g in cls_ae if cls_ae[g]=="DISCORDANT" and g in mt_ae and full(g)]
C=[g for g in cls_ae if cls_ae[g]=="CONCORDANT" and g in mt_ae and full(g)]
a=sum(silent(g) for g in D); b=len(D)-a; c=sum(silent(g) for g in C); d=len(C)-c
orr_fl,p_fl=fisher_exact([[a,b],[c,d]])
# CMH stratified by full-length (2 strata)
def stratum(sub):
    DD=[g for g in cls_ae if cls_ae[g]=="DISCORDANT" and g in mt_ae and full(g)==sub]
    CC=[g for g in cls_ae if cls_ae[g]=="CONCORDANT" and g in mt_ae and full(g)==sub]
    a=sum(silent(g) for g in DD); b=len(DD)-a; c=sum(silent(g) for g in CC); d=len(CC)-c
    return a,b,c,d
tables=[stratum(True),stratum(False)]
num=sum(a*d/(a+b+c+d) for (a,b,c,d) in tables if (a+b+c+d)>0)
den=sum(b*c/(a+b+c+d) for (a,b,c,d) in tables if (a+b+c+d)>0)
cmh_or=num/den if den>0 else float("nan")
# CMH chi-square
R=sum((a+b)*(a+c)/(a+b+c+d) for (a,b,c,d) in tables if (a+b+c+d)>0)
A=sum(a for (a,b,c,d) in tables)
V=sum((a+b)*(c+d)*(a+c)*(b+d)/((a+b+c+d)**2*(a+b+c+d-1)) for (a,b,c,d) in tables if (a+b+c+d)>1)
cmh_chi=(abs(A-R)-0.5)**2/V if V>0 else float("nan")
cmh_p=2*(1-norm.cdf(math.sqrt(cmh_chi))) if cmh_chi==cmh_chi else None

# ---- (d) other genomes (DIAMOND best-hit vs label; no synteny class available) ----
other = {}
for gm in ["anguivi","macrocarpon","torvum"]:
    if not os.path.exists(SC/f"diamond_{gm}_vs_tomato.tsv"): other[gm]="diamond missing"; continue
    genes=parse_gff(GENOMES[gm][0]); dia=load_diamond(SC/f"diamond_{gm}_vs_tomato.tsv")
    lg=PL.groups(genes)
    multi=[lab for lab,gs in lg.items() if len(gs)>=2]
    # best-hit-agrees-with-label-as-own-gene: here "syntenic" unknown; report how often the best DIAMOND hit of ANY
    # copy to the label gene is the SAME copy the GFF would pick (the label is a transfer). Report fraction of multi
    # labels where >1 copy hits the label (ambiguous transfer) as the comparable statistic.
    amb=sum(1 for lab in multi if sum(1 for g in lg[lab] if dia.get(g,{}).get(lab,0)>0)>1)
    other[gm]=dict(n_multi_labels=len(multi), ambiguous_multi_hit=amb,
                   note="no MCScanX synteny for this genome in-repo; reported as ambiguous-transfer rate, not best!=syntenic")

# ---- write ----
with open(RES/"Table_A5b_label_choice.tsv","w") as fh:
    fh.write("# A5b aethiopicum label-choice: labels on >=2 genes with exactly 1 CONCORDANT. best_hit vs syntenic.\n")
    fh.write("label\tcopies\tsyntenic_copy\tbest_hit_copy\tbit_syntenic\tbit_best\tbest!=syntenic\tbest_maxTPM\tsyn_maxTPM\tbest_fulllen\tsyn_fulllen\n")
    for r in sorted(rows_ae,key=lambda x:x["label"]):
        fh.write(f"{r['label']}\t{r['copies']}\t{r['syntenic']}\t{r['best_hit']}\t{r['bit_syn']}\t{r['bit_best']}\t{r['mismatch']}\t{r['best_silent']}\t{r['syn_silent']}\t{r['best_fulllen']}\t{r['syn_fulllen']}\n")
out=dict(a_LOCAL_DISTANT=dict(DISCORDANT_total=sum(1 for c in cls_ae.values() if c=="DISCORDANT"),LOCAL=loc,DISTANT=dist),
         b_label_choice_aethiopicum=res_ae,
         c_H2_fulllength=dict(table=[a,b,c,d],OR=round(orr_fl,3),p=p_fl),
         c_H2_CMH=dict(strata_fulllen_then_not=tables,CMH_OR=round(cmh_or,3),CMH_chi2=round(cmh_chi,3),p=cmh_p),
         d_other_genomes=other)
json.dump(out,open(RES/"a5b_label_choice.json","w"),indent=2,default=str)
print("=== A5b ===")
print(f"(a) DISCORDANT {out['a_LOCAL_DISTANT']['DISCORDANT_total']}: LOCAL(+-10 genes) {loc}, DISTANT {dist}")
print(f"(b) aeth: {res_ae['n_labels']} labels (>=2 copies, exactly 1 CONCORDANT); best!=syntenic {res_ae['n_mismatch']} "
      f"-> P={res_ae['P_best_ne_syntenic']} CI{res_ae['CI95']}")
print(f"    McNemar silence best-hit vs syntenic: b={res_ae['mcnemar']['best_silent_syn_not']} c={res_ae['mcnemar']['syn_silent_best_not']} p={res_ae['mcnemar']['p']}")
print(f"    CONTROL GAME4 Solyc12g006460: {res_ae['control_GAME4']}")
print(f"(c) H2 full-length-only: table={[a,b,c,d]} OR={orr_fl:.2f} p={p_fl:.2e}; CMH OR={cmh_or:.2f} p={cmh_p}")
print(f"(d) other genomes: {other}")
