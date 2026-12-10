#!/usr/bin/env python3
"""Switch the A5b/S24 best_fulllen / syn_fulllen columns from the GFF Pfam-tag proxy to the hmmscan
definition (Pfam-A --cut_ga, >=80% HMM coverage; the S20/script-77 domain-complete criterion), now that the
manuscript uses that definition (doc 46). Recompute the two columns for every S24 copy from the hmmsearch
domtbls, rewrite results/.../Table_A5b_label_choice.tsv and the S24 dataset (column descriptions updated),
and report how many calls flip. No manuscript text; no other column changed."""
import re,csv,math,pathlib,collections
ROOT=pathlib.Path(__file__).resolve().parents[2]
RES=ROOT/"results/phase1b_pangenome"
SC=ROOT/"results/phase1b_pangenome/_label_audit_inputs"   # inputs of the 2026-12-07 rebuild (see results/phase1b_pangenome/README_label_audit_fix.md)
TOM_PROT=ROOT/"data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta"
AE_FA=ROOT/"data/genomes/aethiopicum/Saethiopicum_proteins.fasta"
A5B=RES/"Table_A5b_label_choice.tsv"
S24=ROOT/"docs/manuscript/PLOS_supporting_datasets/S24_Dataset.tsv"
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
tom_len=prot_lengths(TOM_PROT, lambda h: tgene(h[1:].split()[0]))
plen_ae=prot_len_gene(AE_FA)
# hmmsearch domtbls: col1=target(seq) col6=qlen(HMM length) col16/17=hmm from/to
best_cov=collections.defaultdict(float)
for dt in ["a5b_dc_pfam_search.domtbl","s24_missing.domtbl"]:
    p=SC/dt
    if not p.exists(): raise SystemExit(f"missing domtbl {p}")
    for line in open(p):
        if line.startswith("#"): continue
        f=line.split()
        if len(f)<17: continue
        seq=f[0];qlen=int(f[5]);hf=int(f[15]);ht=int(f[16]);cov=(ht-hf+1)/qlen
        if cov>best_cov[seq]: best_cov[seq]=cov
# universe of genes actually submitted to hmmsearch (so "no domtbl row" = scanned-no-domain, cov 0, not unscanned)
scanned=set()
for fa in ["a5b_dc_longest.faa","s24_missing.faa"]:
    for l in open(SC/fa):
        if l.startswith(">"): scanned.add(l[1:].strip())
def full_hmm(g,lab):
    return plen_ae.get(g,0)>=0.8*tom_len.get(lab,1e9) and best_cov.get(g,0.0)>=0.80
# ---- rewrite Table_A5b ----
rows=open(A5B).read().splitlines()
hdr_comment=rows[0]; col=rows[1].split("\t")
ib=col.index("best_fulllen");isy=col.index("syn_fulllen")
ibc=col.index("best_hit_copy");isc=col.index("syntenic_copy");il=col.index("label")
flip_b=flip_s=0;miss=set()
out=[hdr_comment,"\t".join(col)]
for line in rows[2:]:
    f=line.split("\t")
    lab=f[il];b=f[ibc];s=f[isc]
    for g in (b,s):
        if g not in scanned: miss.add(g)   # truly never submitted to hmmsearch
    nb=full_hmm(b,lab);ns=full_hmm(s,lab)
    if str(nb)!=f[ib]: flip_b+=1
    if str(ns)!=f[isy]: flip_s+=1
    f[ib]=str(nb);f[isy]=str(ns)
    out.append("\t".join(f))
open(A5B,"w").write("\n".join(out)+"\n")
# ---- rebuild S24 from Table_A5b (header comment: new fulllen definition) ----
data=[l for l in open(A5B) if not l.startswith("#")]
hdr=("# S24 Dataset. Label-choice test: for each sollyc4.0_ID on >=2 S. aethiopicum genes with exactly one syntenic (CONCORDANT) copy, DIAMOND best-hit copy vs the syntenic copy.\n"
"# Columns:\n"
"#   label — sollyc4.0_ID\n"
"#   copies — aeth genes sharing the label\n"
"#   syntenic_copy — the CONCORDANT (MCScanX-syntenic) copy\n"
"#   best_hit_copy — the highest-DIAMOND-bitscore copy to the labelled tomato protein\n"
"#   bit_syntenic / bit_best — DIAMOND bitscores\n"
"#   best!=syntenic — mismatch (best hit is not the syntenic copy)\n"
"#   best_maxTPM / syn_maxTPM — max TPM of each copy\n"
"#   best_fulllen / syn_fulllen — length>=0.8x tomato AND a Pfam-A domain (hmmscan --cut_ga) covering >=80% of its HMM (the S20 domain-complete criterion; replaces the earlier GFF Pfam-tag proxy, see doc 46)\n"
"#   syn_block_class — ORTHOLOGOUS / PARALOGOUS / NA: the MCScanX ae<->tomato block carrying the syntenic copy, classed by its median Ks against the A5d orthologous/paralogous cutoff (Ks=0.367); NA = syntenic copy not placed in an ae<->tomato block.\n")
open(S24,"w").write(hdr+"".join(data))
print(f"best_fulllen flips: {flip_b}; syn_fulllen flips: {flip_s}")
print(f"copies length-OK but never scanned (cov defaults 0): {len(miss)}", sorted(miss)[:10])
# verify new counts
r=list(csv.reader(data,delimiter="\t"));h=r[0]
print("new best_fulllen True:",sum(1 for x in r[1:] if x[h.index('best_fulllen')]=='True'),
      "| syn_fulllen True:",sum(1 for x in r[1:] if x[h.index('syn_fulllen')]=='True'),"of",len(r)-1)
