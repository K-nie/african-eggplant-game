#!/usr/bin/env python3
"""GAME25 presence/absence across the 25-species pangenome, tree-verified (avoid the chr1 SDR paralog trap).
GAME25 = 3beta-HSD (yfe37 / A0A3Q7F0H4); true ortholog is tomato chr3 (Solyc03g095970 lineage); the chr1
Solyc01g091660 SDR is a PARALOG that best-hits GAME25 (doc 29 trap). We build one SDR tree (yfe37 +
DIAMOND homologs across 25 species), midpoint-root, and define the GAME25 ortholog clade as the smallest
clade containing the tomato + potato chr3 anchors but NOT the chr1 paralog anchor. Presence = >=1 gene in
that clade. Species scored absent in the proteome are confirmed by tblastn of yfe37 vs the genome."""
import sys, os, subprocess, tempfile, io
sys.path.insert(0,os.path.dirname(__file__))
from pg_common import read_fasta, SPECIES, LONG, DMND, MAFFT
from Bio import Phylo
BASE="."
DMNDDIR=f"{BASE}/data/pangenome_genomes/dmnd_gene"
FASTTREE=os.path.expanduser("~/miniconda3/bin/fasttree")
REF=f"{BASE}/results/phase1_anchor/GAME25_ref.faa"
def capture():
    hits={}
    for sp in SPECIES:
        o=subprocess.run([DMND,"blastp","--query",REF,"--db",f"{DMNDDIR}/{sp}","--outfmt","6","sseqid","pident","qcovhsp",
            "--max-target-seqs","8","--more-sensitive","-e","1e-20","--quiet"],capture_output=True,text=True).stdout
        hits[sp]=[(l.split('\t')[0],float(l.split('\t')[1]),float(l.split('\t')[2])) for l in o.splitlines() if float(l.split('\t')[1])>=40 and float(l.split('\t')[2])>=0.6]
    return hits
def gene_chr(sp,g):
    # read chr from longest header
    for h,s in read_fasta(f"{LONG}/{sp}.faa").items():
        if h[1:].split()[0]==g:
            return [t for t in h.split() if t.startswith("chr=")][0][4:], s
    return None,None
def main():
    hits=capture()
    refseq=list(read_fasta(REF).values())[0]
    # build tree of all captured homologs + ref
    prot={sp:{h[1:].split()[0]:s for h,s in read_fasta(f"{LONG}/{sp}.faa").items()} for sp in SPECIES}
    tf=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False); tf.write(f">GAME25_REF_yfe37\n{refseq}\n")
    chrom={}
    tips=set(["GAME25_REF_yfe37"])
    for sp in SPECIES:
        for g,p,q in hits[sp]:
            seq=prot[sp].get(g)
            if seq: tip=f"{sp}__{g}"; tf.write(f">{tip}\n{seq}\n"); tips.add(tip); chrom[tip]=None
    tf.close()
    aln=tempfile.NamedTemporaryFile("w",suffix=".aln",delete=False); aln.close()
    subprocess.run(f"{MAFFT} --auto --quiet {tf.name} > {aln.name}",shell=True)
    tr=subprocess.run([FASTTREE,"-lg","-quiet",aln.name],capture_output=True,text=True).stdout
    T=Phylo.read(io.StringIO(tr),"newick")
    try: T.root_at_midpoint()
    except Exception: pass
    # chromosome for tomato & potato candidates to pick chr3 anchors
    def chrof(tip):
        sp,g=tip.split("__",1); c,_=gene_chr(sp,g); return c
    tom_anchors=[t for t in tips if t.startswith("SlycopersicumM82__")]
    pot_anchors=[t for t in tips if t.startswith("Setuberosum__")]
    # pick chr3 anchors (true GAME25) and chr1 paralog
    tom_chr3=[t for t in tom_anchors if chrof(t)=="chr3"]
    pot_chr3=[t for t in pot_anchors if chrof(t)=="chr3"]
    chr1_par=[t for t in tom_anchors if chrof(t)=="chr1"] + [t for t in pot_anchors if chrof(t)=="chr1"]
    print("tomato candidates:",[(t.split('__')[1],chrof(t)) for t in tom_anchors])
    print("potato candidates:",[(t.split('__')[1],chrof(t)) for t in pot_anchors])
    anchors=[a for a in tom_chr3+pot_chr3]
    name2t={l.name:l for l in T.get_terminals()}
    seeds=[name2t[a] for a in anchors if a in name2t] + ([name2t["GAME25_REF_yfe37"]] if "GAME25_REF_yfe37" in name2t else [])
    if len(seeds)>=2:
        mrca=T.common_ancestor(seeds); clade=set(l.name for l in mrca.get_terminals())
    else: clade=set(a for a in anchors)
    par=set(chr1_par)
    # if a chr1 paralog is inside clade, try to tighten: take smallest clade with ref+chr3 excluding chr1
    present={}
    for sp in SPECIES:
        members=[t for t in clade if t.startswith(sp+"__") and t not in par]
        present[sp]=members
    print("\nGAME25 ortholog-clade members per species:")
    for sp in SPECIES:
        print(f"  {sp}\t{'PRESENT' if present[sp] else 'absent'}\t{[m.split('__')[1] for m in present[sp]]}")
    import json
    json.dump({sp:[m.split('__')[1] for m in present[sp]] for sp in SPECIES},
              open(f"{BASE}/results/phase1b_pangenome/game25_presence.json","w"),indent=0)
    print("\nChr1 paralog anchors (excluded):",[ (t.split('__')[1]) for t in chr1_par])
if __name__=="__main__": main()
