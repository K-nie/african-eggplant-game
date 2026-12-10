#!/usr/bin/env python3
"""GAME25 syntenic scan across the 25-species pangenome (NO best-hit calls).
For each species: locate the genes syntenic with tomato's GAME25 flankers (sollyc4.0_ID
Solyc03g095960 and Solyc03g095973), take the genomic interval between them on their shared
chromosome, tblastn the canonical GAME25 protein (ITAG Solyc03g095970, 260 aa) against that
interval, and report present(full-length)/fragment/absent with the tblastn hit and the interval's
N-content. Also records whether a gene is annotated GAME25 (tagged Solyc03g095970) and on which
chromosome (syntenic vs dispersed). Genomes extracted + deleted one at a time to bound disk."""
import os, re, subprocess, sys, glob, tempfile
sys.path.insert(0,os.path.dirname(__file__))
from pg_common import SPECIES
B="."
EX=f"{B}/data/pangenome_genomes/extracted"
GZ=f"{B}/data/pangenome_genomes"
WORK=f"{B}/data/pangenome_genomes/_game25_tmp"      # gitignored parent; extracted genome lands here
os.makedirs(WORK,exist_ok=True)
SAM="/opt/homebrew/bin/samtools"; TBLASTN="/opt/homebrew/bin/tblastn"
QUERY=f"scratch/g25/game25_itag.faa"
QLEN=260
def gff_tagged(sp, tag):
    """return list of (chrom,beg,end,geneid) for genes whose sollyc4.0_ID == tag."""
    out=[]
    for ln in open(f"{EX}/{sp}_genes.gff3"):
        if ln.startswith("#"): continue
        f=ln.rstrip("\n").split("\t")
        if len(f)<9 or f[2]!="gene": continue
        m=re.search(r"sollyc4\.0_ID="+re.escape(tag)+r"(?:[;\.]|$)",f[8])
        if m:
            gid=re.search(r"ID=gene:(\S+?);",f[8])
            out.append((f[0],int(f[3]),int(f[4]),gid.group(1) if gid else "?"))
    return out
def genome_member(sp):
    # tar member name = <prefix>.fasta ; prefix may differ (Phygri1.3.fixed -> Phygri1.3.fixed.fasta?)
    gz=f"{GZ}/{sp}.genome_annotation.gz"
    names=subprocess.run(["tar","tzf",gz],capture_output=True,text=True).stdout.split()
    for n in names:
        if n.endswith(".fasta") and "cds" not in n and "protein" not in n: return gz,n
    return gz,None
def run_species(sp):
    L=gff_tagged(sp,"Solyc03g095960"); R=gff_tagged(sp,"Solyc03g095973"); G=gff_tagged(sp,"Solyc03g095970")
    # choose flanker pair on a shared chromosome (prefer the chr where both occur)
    pair=None
    for l in L:
        for r in R:
            if l[0]==r[0]: pair=(l,r); break
        if pair: break
    if not pair:
        return dict(sp=sp,status="NO_SYNTENIC_FLANKERS",flankL=L[:1],flankR=R[:1],game25_tag=G)
    l,r=pair; chrom=l[0]; start=min(l[1],r[1]); end=max(l[2],r[2]); ilen=end-start+1
    # annotated GAME25 in the syntenic interval?
    g_in=[g for g in G if g[0]==chrom and not(g[2]<start or g[1]>end)]
    g_other=[g for g in G if g not in g_in]
    # extract genome, pull interval, tblastn + N-content
    gz,member=genome_member(sp)
    gpath=f"{WORK}/{sp}.genome.fasta"
    if not os.path.exists(gpath):
        subprocess.run(["bash","-c",f"tar xzf '{gz}' -O '{member}' > '{gpath}'"],check=True)
    if not os.path.exists(gpath+".fai"): subprocess.run([SAM,"faidx",gpath],check=True)
    region=f"{chrom}:{start}-{end}"
    seq=subprocess.run([SAM,"faidx",gpath,region],capture_output=True,text=True).stdout
    # N-content
    body="".join(ln for ln in seq.splitlines() if not ln.startswith(">"))
    ncount=body.upper().count("N"); nfrac=ncount/max(len(body),1)
    # tblastn GAME25 vs interval
    with tempfile.NamedTemporaryFile("w",suffix=".fa",delete=False) as fh: fh.write(seq); subj=fh.name
    tb=subprocess.run([TBLASTN,"-query",QUERY,"-subject",subj,"-outfmt",
        "6 pident length evalue qstart qend sstart send","-evalue","1e-3","-max_target_seqs","5"],
        capture_output=True,text=True).stdout.strip()
    os.unlink(subj)
    hits=[x.split("\t") for x in tb.splitlines()] if tb else []
    # best hit = max (pident*coverage proxy): take longest high-id
    best=None
    if hits:
        def score(h): return float(h[1])*float(h[0])   # length*pident
        best=max(hits,key=score)
    # classify (no best-hit ortholog calls at the gene level: this is tblastn coverage of the canonical GAME25 in the SYNTENIC interval)
    if best:
        pid=float(best[0]); alen=int(best[1]); cov=alen/QLEN
        if pid>=70 and cov>=0.85: call="present_fulllength"
        elif cov>=0.3 or pid>=60: call="fragment"
        else: call="absent_(only_low_SDR_homology)"
    else:
        call="absent_(no_tblastn_hit)"
    # cleanup genome to bound disk
    for ext in ("",".fai"):
        p=gpath+ext
        if os.path.exists(p): os.remove(p)
    return dict(sp=sp,status="OK",chrom=chrom,region=region,ilen=ilen,nfrac=round(nfrac,4),ncount=ncount,
                game25_in_interval=bool(g_in),game25_dispersed=[(g[0],g[3]) for g in g_other],
                tblastn_best=(best if best else None),n_hits=len(hits),call=call)
if __name__=="__main__":
    import json
    results=[]
    for sp in SPECIES:
        try: r=run_species(sp)
        except Exception as e: r=dict(sp=sp,status="ERROR",err=str(e))
        results.append(r)
        b=r.get("tblastn_best"); bs=f"pid={b[0]} len={b[1]} e={b[2]}" if b else "no hit"
        print(f"{sp:18} {r.get('call','-'):30} syn_chr={r.get('chrom','-'):6} ilen={r.get('ilen','-')} "
              f"N={r.get('nfrac','-')} game25_annot_in_interval={r.get('game25_in_interval','-')} "
              f"dispersed={r.get('game25_dispersed','-')} tblastn[{bs}]",flush=True)
    json.dump(results,open(f"{B}/results/phase1b_pangenome/game25_synteny.json","w"),indent=1)
    print("\nwrote results/phase1b_pangenome/game25_synteny.json")
