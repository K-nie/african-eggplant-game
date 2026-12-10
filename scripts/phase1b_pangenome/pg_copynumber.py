#!/usr/bin/env python3
"""Pangenome copy-number per GAME/SGT family across 25 Solanum species, tree-verified orthology.
Method: DIAMOND-capture each family's homologs (anchor = the resolved study-genome ortholog proteins),
build a FastTree, midpoint-root, take the MRCA clade of the study-genome ortholog anchors, and count
each species' genes inside that ortholog clade. The 4 study genomes (Saethiopicum/Sanguivi/Smacrocarpon/
Storvum = aeth/ang/mac/tor) are present in the pangenome set with identical IDs -> their counts VALIDATE
the method against the Phase-1 synteny-anchored resolved counts. GAME25 handled separately (absent)."""
import os, glob, subprocess, tempfile, sys
sys.path.insert(0,os.path.dirname(__file__))
from pg_common import read_fasta, SPECIES, LONG, DMND, MAFFT
from Bio import Phylo
import io
BASE="."
FASTTREE=os.path.expanduser("~/miniconda3/bin/fasttree")
DMNDDIR=f"{BASE}/data/pangenome_genomes/dmnd_gene"
STUDY={"Saethiopicum":"aeth","Sanguivi":"ang","Smacrocarpon":"mac","Storvum":"tor"}
# ORTH main-copy ortholog anchor per study genome (None = resolved absent); resolved = (aeth,ang,mac,tor)
FAM={
 "GAME1":dict(cls="core",anch=("Solaet3_07g025830","Solang8_07g023950","Solmac3_07g016130","Soltor1_07g014640"),res=(1,1,1,1)),
 "GAME2":dict(cls="core",anch=("Solaet3_07g025770","Solang8_07g023880","Solmac3_07g016090","Soltor1_10g021360"),res=(1,1,1,2)),
 "GAME4":dict(cls="core",anch=("Solaet3_10g021600","Solaet3_08g005700","Solang8_10g021550","Solang8_08g006260","Solmac3_10g020950",None),res=(2,2,2,1)),
 "GAME6":dict(cls="core",anch=("Solaet3_07g025820","Solang8_07g023940","Solmac3_07g016120","Soltor1_07g014630"),res=(1,1,2,1)),
 "GAME7":dict(cls="core",anch=("Solaet3_07g036450","Solang8_07g033970","Solmac3_07g026310",None),res=(1,1,1,0)),
 "GAME11":dict(cls="core",anch=("Solaet3_07g025790","Solang8_07g023890","Solmac3_07g016110","Soltor1_07g014620"),res=(1,1,1,1)),
 "GAME12":dict(cls="core",anch=("Solaet3_10g021610","Solang8_10g021560","Solmac3_10g020960","Soltor1_03g000420"),res=(1,1,1,1)),
 "GAME8":dict(cls="core",anch=("Solaet3_06g020000","Solang8_06g020210","Solmac3_06g018390","Soltor1_06g019490"),res=(1,2,1,1),
             refseed=["SlGAME8_25S","SmGAME8_25R"],
             paralog=["Solaet3_06g020010","Solang8_06g020200","Solang8_06g020220","Solmac3_06g018400"]),
 "GAME31":dict(cls="detox",anch=("Solaet3_01g001010","Solang8_01g001030","Solmac3_01g001170","Soltor1_01g001120"),res=(2,2,4,4)),
 "GAME17":dict(cls="detox",anch=("Solaet3_07g008740","Solang8_07g008430",None,None),res=(1,1,0,0)),
 "GAME18":dict(cls="detox",anch=("Solaet3_12g007260","Solang8_12g006750","Solmac3_12g006910",None),res=(1,1,1,0)),
 "E8":dict(cls="detox",anch=("Solaet3_09g023180","Solang8_09g024640",None,"Soltor1_09g024470"),res=(1,1,0,1)),
 "GAME9_ERF":dict(cls="regulator",anch=("Solaet3_01g025970","Solang8_01g026960","Solmac3_01g025120","Soltor1_01g025910"),res=(1,1,1,2)),
 "GAME15":dict(cls="scaffold",anch=("Solaet3_07g025750","Solang8_07g023860","Solmac3_07g016070","Soltor1_07g014560"),res=(1,1,1,1)),
 "SGT1":dict(cls="sterolGT",anch=("Solaet3_06g003210","Solang8_06g003230","Solmac3_06g002520","Soltor1_06g002360"),res=(5,5,1,1)),
 "SGT2":dict(cls="sterolGT",anch=("Solaet3_09g014820","Solang8_09g015760","Solmac3_09g015590","Soltor1_09g015120"),res=(1,1,1,1)),
 "SGT3":dict(cls="sterolGT",anch=("Solaet3_11g011340","Solang8_11g011030","Solmac3_11g010490","Soltor1_11g011990"),res=(1,1,1,1)),
}
STUDYNAME={"aeth":"Saethiopicum","ang":"Sanguivi","mac":"Smacrocarpon","tor":"Storvum"}
# families whose pangenome copy number is NOT reliable from the automated clade pass:
# 2-ODD / decorating-GT arrays where tandem paralogs over/under-capture across species.
# Reported qualitatively; excluded from the quantitative turnover test (need dedicated per-family 2-ODD gene-tree curation).
UNRELIABLE={"GAME31","GAME17","GAME18","E8","GAME8"}
PATHREF={}   # curated reference proteins (tomato/melongena), from data/pathway_refs/pathway_queries.faa
def load_pathref():
    import glob as _g
    p=f"{BASE}/data/pathway_refs/pathway_queries.faa"
    PATHREF.update({h[1:].split()[0]:s for h,s in read_fasta(p).items()})
def anchor_species(gid):
    for pref,abbr in [("Solaet3_","aeth"),("Solang8_","ang"),("Solmac3_","mac"),("Soltor1_","tor")]:
        if gid.startswith(pref): return STUDYNAME[abbr]
    return None
PROT={}
def load_prot():
    for sp in SPECIES: PROT[sp]={h[1:].split()[0]:s for h,s in read_fasta(f"{LONG}/{sp}.faa").items()}
ALLDB=f"{BASE}/data/pangenome_genomes/all25"   # combined DB, tips = species__gene
def diamond_capture(query_faa,pid=50,qcov=0.6,topn=600,captip=220):
    # collect (species, gene, best bitscore), keep the top `captip` homologs by bitscore -> bounded tree size
    best={}
    o=subprocess.run([DMND,"blastp","--query",query_faa,"--db",ALLDB,
        "--outfmt","6","sseqid","pident","qcovhsp","bitscore","--max-target-seqs",str(topn),
        "--more-sensitive","-e","1e-12","--quiet"],capture_output=True,text=True).stdout
    for ln in o.splitlines():
        s,p,q,b=ln.split("\t")
        if float(p)>=pid and float(q)>=qcov:
            sp,g=s.split("__",1)
            if sp in SPECIES:
                key=(sp,g); bs=float(b)
                if key not in best or bs>best[key]: best[key]=bs
    ranked=sorted(best.items(),key=lambda kv:-kv[1])[:captip]
    hits={sp:set() for sp in SPECIES}
    for (sp,g),bs in ranked: hits[sp].add(g)
    return hits
RBH_SEED_SP=["SlycopersicumM82","Setuberosum","Phygri1.3.fixed","Squitoense","Smammosum"]
def rbh_ortholog(anchor_gene,anchor_sp,target_sp):
    """Reciprocal-best-hit ortholog of anchor_gene (in anchor_sp) within target_sp, or None."""
    seq=PROT[anchor_sp].get(anchor_gene)
    if not seq: return None
    qf=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False); qf.write(f">q\n{seq}\n"); qf.close()
    o=subprocess.run([DMND,"blastp","--query",qf.name,"--db",f"{DMNDDIR}/{target_sp}","--outfmt","6","sseqid","pident",
        "--max-target-seqs","1","--more-sensitive","-e","1e-15","--quiet"],capture_output=True,text=True).stdout
    os.unlink(qf.name)
    if not o.strip(): return None
    fwd,pid=o.split("\n")[0].split("\t")[:2]
    if float(pid)<45: return None
    tseq=PROT[target_sp].get(fwd)
    if not tseq: return None
    qf2=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False); qf2.write(f">t\n{tseq}\n"); qf2.close()
    o2=subprocess.run([DMND,"blastp","--query",qf2.name,"--db",f"{DMNDDIR}/{anchor_sp}","--outfmt","6","sseqid",
        "--max-target-seqs","1","--more-sensitive","-e","1e-15","--quiet"],capture_output=True,text=True).stdout
    os.unlink(qf2.name)
    back=o2.split("\n")[0].split("\t")[0] if o2.strip() else None
    return fwd if back==anchor_gene else None   # reciprocal
def run_family(fam):
    cfg=FAM[fam]; anch=cfg["anch"]
    # primary aeth anchor for RBH seeding
    aeth_anchor=next((g for g in anch if g and g.startswith("Solaet3_")),None)
    # write anchor query proteins
    qf=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False)
    seed_tips=[]
    for gid in anch:
        if gid is None: continue
        spname=anchor_species(gid); seq=PROT[spname].get(gid)
        if seq: qf.write(f">{gid}\n{seq}\n"); seed_tips.append(f"{spname}__{gid}")
    # add reciprocal-best-hit ortholog seeds from reference species spread across the tree,
    # so the MRCA clade spans the full ortholog lineage (not just the eggplant subclade)
    rbh_seeds=[]
    if aeth_anchor:
        for rsp in RBH_SEED_SP:
            og=rbh_ortholog(aeth_anchor,"Saethiopicum",rsp)
            if og:
                seq=PROT[rsp].get(og)
                if seq: qf.write(f">{og}\n{seq}\n"); rbh_seeds.append(f"{rsp}__{og}"); seed_tips.append(f"{rsp}__{og}")
    # curated reference-protein seeds (not genome genes; broaden the clade without being counted)
    refseed_tips=[]
    for lab in cfg.get("refseed",[]):
        if lab in PATHREF: qf.write(f">REF__{lab}\n{PATHREF[lab]}\n"); refseed_tips.append(f"REF__{lab}"); seed_tips.append(f"REF__{lab}")
    qf.close()
    hits=diamond_capture(qf.name); os.unlink(qf.name)
    # force-include the anchor genes themselves (never let capping drop a seed)
    for gid in anch:
        if gid is None: continue
        spn=anchor_species(gid)
        if spn and gid in PROT[spn]: hits[spn].add(gid)
    for tip in rbh_seeds:
        spn,gid=tip.split("__",1)
        if gid in PROT[spn]: hits[spn].add(gid)
    # build candidate fasta (species__gene tips)
    tf=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False)
    tipset=set()
    for sp in SPECIES:
        for g in hits[sp]:
            seq=PROT[sp].get(g)
            if seq: tip=f"{sp}__{g}"; tf.write(f">{tip}\n{seq}\n"); tipset.add(tip)
    for tip in refseed_tips:   # curated reference proteins as tree tips (not counted; sp 'REF' not in SPECIES)
        lab=tip.split("__",1)[1]
        if lab in PATHREF: tf.write(f">{tip}\n{PATHREF[lab]}\n"); tipset.add(tip)
    tf.close()
    ntips=len(tipset)
    # align + tree
    aln=tempfile.NamedTemporaryFile("w",suffix=".aln",delete=False); aln.close()
    subprocess.run(f"{MAFFT} --auto --quiet {tf.name} > {aln.name}",shell=True)
    tr=subprocess.run([FASTTREE,"-lg","-quiet",aln.name],capture_output=True,text=True).stdout
    os.unlink(tf.name); os.unlink(aln.name)
    T=Phylo.read(io.StringIO(tr),"newick")
    try: T.root_at_midpoint()
    except Exception: pass
    present_seed=[t for t in seed_tips if t in tipset]
    # MRCA clade of seed anchors
    name2term={l.name:l for l in T.get_terminals()}
    seeds=[name2term[s] for s in present_seed if s in name2term]
    if len(seeds)>=2: mrca=T.common_ancestor(seeds); clade=set(l.name for l in mrca.get_terminals())
    elif len(seeds)==1: clade={seeds[0].name}
    else: clade=set()
    paralog=set(cfg.get("paralog",[]))
    counts={}
    members={}
    for sp in SPECIES:
        c=[t for t in clade if t.startswith(sp+"__") and t.split("__",1)[1] not in paralog]
        counts[sp]=len(c); members[sp]=sorted(x.split("__",1)[1] for x in c)
    return counts, members, ntips, present_seed
if __name__=="__main__":
    load_prot(); load_pathref()
    import json
    outrows=[]; valrows=[]
    allmembers={}
    mo=open(f"{BASE}/results/phase1b_pangenome/copynumber_matrix.tsv","w")
    mo.write("gene\tclass\treliable\t"+"\t".join(SPECIES)+"\n"); mo.flush()
    for fam in FAM:
        counts,members,ntips,seeds=run_family(fam)
        allmembers[fam]=members
        study=tuple(counts[STUDYNAME[a]] for a in ["aeth","ang","mac","tor"])
        ok="OK" if study==FAM[fam]["res"] else "MISMATCH"
        rel="no" if fam in UNRELIABLE else "yes"
        valrows.append((fam,FAM[fam]["res"],study,ok,ntips))
        outrows.append((fam,FAM[fam]["cls"],counts))
        mo.write(fam+"\t"+FAM[fam]["cls"]+"\t"+rel+"\t"+"\t".join(str(counts[sp]) for sp in SPECIES)+"\n"); mo.flush()
        print(f"{fam:10} cls={FAM[fam]['cls']:9} reliable={rel:3} resolved={FAM[fam]['res']} study={study} {ok}  (tips={ntips})",flush=True)
    mo.close()
    json.dump(allmembers,open(f"{BASE}/results/phase1b_pangenome/ortholog_members.json","w"),indent=0)
    print("\nVALIDATION (study-genome counts vs Phase-1 resolved):")
    for fam,res,study,ok,ntips in valrows: print(f"  {fam:10} {ok:9} resolved={res} got={study}")
