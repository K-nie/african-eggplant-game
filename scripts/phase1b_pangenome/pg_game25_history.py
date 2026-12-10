#!/usr/bin/env python3
"""GAME25 presence history on the 25-species pangenome tree (Dollo + Sankoff/Fitch).
Presence character is ORTHOLOG-VERIFIED (syntenic full-length OR a translocated gene that nests in the
GAME25 ortholog clade, not the Solyc01g091660 paralog clade): tomato, potato, S. muricatum (chr1, 90% id).
Reports the gain/loss event(s), the branch they fall on, and the outgroups that lack GAME25."""
import sys, os, io
sys.path.insert(0,os.path.dirname(__file__))
from Bio import Phylo
B="."
TREE=f"{B}/results/phase1b_pangenome/pangenome_species_tree.nwk"
PRESENT_ORTH={"SlycopersicumM82","Setuberosum","SmuricatumHap1","SmuricatumHap2"}  # ortholog-verified
PRESENT_SYN={"SlycopersicumM82","Setuberosum"}                                     # syntenic-block only
def fitch(T, present):
    # unordered binary Fitch: up-pass sets, down-pass states, count changes + list branches
    up={}
    def post(cl):
        if cl.is_terminal():
            up[cl]={1 if cl.name in present else 0}; return up[cl]
        s=[post(c) for c in cl.clades]
        it=set.intersection(*s); up[cl]=it if it else set.union(*s); return up[cl]
    post(T.root)
    state={}; changes=[]
    def pre(cl,parent):
        if cl.is_terminal(): state[cl]=1 if cl.name in present else 0
        else:
            if parent is not None and parent in up[cl]: state[cl]=parent
            else: state[cl]=min(up[cl])
        for c in cl.clades:
            pre(c,state[cl])
    pre(T.root,None)
    # count changes on each branch (child != its parent state)
    def walk(cl):
        for c in cl.clades:
            if state[c]!=state[cl]:
                kind="GAIN" if state[c]==1 else "LOSS"
                leaves=[t.name for t in c.get_terminals()]
                changes.append((kind, leaves if len(leaves)<=6 else f"{len(leaves)}-taxon clade: {leaves[:3]}...", state[cl],state[c]))
            walk(c)
    walk(T.root)
    return state[T.root], changes
def dollo(T, present):
    # gene gained at most once: gain at MRCA of all present taxa; losses where a present-ancestor subtree lost it
    terms=[t for t in T.get_terminals() if t.name in present]
    if not terms: return None,[]
    mrca=T.common_ancestor(terms) if len(terms)>1 else terms[0]
    gains=[("GAIN at MRCA of present taxa", [t.name for t in (mrca.get_terminals() if not mrca.is_terminal() else [mrca])])]
    # losses: within the mrca clade, any terminal absent, or subclade fully absent -> minimal loss branches
    losses=[]
    def walk(cl):
        # if this clade has NO present descendant but its parent subtree did -> a loss; mark and stop
        desc=[t.name for t in (cl.get_terminals() if not cl.is_terminal() else [cl])]
        if not any(d in present for d in desc):
            losses.append(desc if len(desc)<=6 else f"{len(desc)}-taxon clade")
            return
        for c in cl.clades: walk(c)
    for c in mrca.clades if not mrca.is_terminal() else []: walk(c)
    return gains, losses
def run(label, present):
    T=Phylo.read(TREE,"newick")
    root_state, changes = fitch(T, present)
    print(f"\n### {label}: present = {sorted(present)}")
    print(f"FITCH/Sankoff(equal cost): root(Physalis) state = {'present' if root_state else 'ABSENT'}; "
          f"{len(changes)} change(s):")
    for k,where,ps,cs in changes: print(f"   {k}: {where}")
    T2=Phylo.read(TREE,"newick")
    gains,losses=dollo(T2,present)
    print(f"DOLLO (gene gained <=1x): gain=1 at MRCA of present taxa; losses within = {len(losses)}")
    if losses: 
        for l in losses: print(f"   LOSS: {l}")
if __name__=="__main__":
    run("ORTHOLOG-VERIFIED (tomato+potato+pepino)", PRESENT_ORTH)
    run("SYNTENIC-BLOCK ONLY (tomato+potato)", PRESENT_SYN)
    # name outgroups lacking it
    T=Phylo.read(TREE,"newick")
    allsp=[t.name for t in T.get_terminals()]
    print("\nOUTGROUPS/lineages LACKING GAME25 (ortholog-verified):",
          sorted(set(allsp)-PRESENT_ORTH))
