#!/usr/bin/env python3
"""Ordered Sankoff duplication/loss turnover per gene on the 25-taxon pangenome species tree,
then per-class turnover with a permutation test of core vs periphery (and vs sterolGT).
Turnover(gene) = minimum total |copy-number change| (ordered-state parsimony) over all branches,
i.e. the fewest single-copy gain/loss steps reconciling the observed copy numbers on the tree."""
import sys, os, io, random
sys.path.insert(0,os.path.dirname(__file__))
from pg_common import SPECIES
from Bio import Phylo
BASE="."
TREE=f"{BASE}/results/phase1b_pangenome/pangenome_species_tree.nwk"
MAT=f"{BASE}/results/phase1b_pangenome/copynumber_matrix.tsv"
def sankoff(tree, tipvals):
    maxk=max(tipvals.values()); K=maxk+1
    INF=float("inf")
    def cost(n):
        if n.is_terminal():
            v=tipvals[n.name]; return [0 if k==v else INF for k in range(K)]
        child=[cost(c) for c in n.clades]
        res=[0.0]*K
        for k in range(K):
            tot=0.0
            for cc in child:
                tot+=min(cc[j]+abs(k-j) for j in range(K))
            res[k]=tot
        return res
    root=cost(tree.root)
    return min(root)   # min over root states = total turnover events
def load_matrix(reliable_only=True):
    rows=[]
    with open(MAT) as fh:
        hdr=fh.readline().rstrip("\n").split("\t"); cols=hdr[3:]   # gene,class,reliable,<species...>
        for ln in fh:
            f=ln.rstrip("\n").split("\t"); gene=f[0]; cls=f[1]; rel=f[2]
            if reliable_only and rel!="yes": continue
            vals={cols[i]:int(f[3+i]) for i in range(len(cols))}
            rows.append((gene,cls,vals))
    return rows
def main():
    T=Phylo.read(TREE,"newick")
    rows=load_matrix()
    # GAME25 row appended by caller if present in matrix
    per=[]
    for gene,cls,vals in rows:
        tip={sp:vals.get(sp,0) for sp in SPECIES}
        tv=sankoff(T,tip); per.append((gene,cls,tv,sum(tip.values())))
    print("gene\tclass\tturnover\ttotal_copies_25sp")
    for g,c,t,s in per: print(f"{g}\t{c}\t{t:g}\t{s}")
    # class grouping: periphery = detox+regulator+scaffold
    def grp(c): return "core" if c=="core" else ("sterolGT" if c=="sterolGT" else "periphery")
    from collections import defaultdict
    gt=defaultdict(list)
    for g,c,t,s in per: gt[grp(c)].append(t)
    means={k:sum(v)/len(v) for k,v in gt.items()}
    print("\nCLASS MEANS:", {k:round(v,3) for k,v in means.items()}, {k:len(v) for k,v in gt.items()})
    # permutation test (EXACT enumeration of all label assignments over the pooled genes)
    import itertools
    def permtest(a_lab,b_lab):
        labs=[grp(c) for g,c,t,s in per]; vals=[t for g,c,t,s in per]
        idxA=[i for i,l in enumerate(labs) if l==a_lab]; idxB=[i for i,l in enumerate(labs) if l==b_lab]
        pool=idxA+idxB; nA=len(idxA); poolvals=[vals[i] for i in pool]
        obs=sum(vals[i] for i in idxA)/nA - sum(vals[i] for i in idxB)/len(idxB)
        tot=0; hit=0; N=len(poolvals); S=sum(poolvals)
        for combo in itertools.combinations(range(N),nA):
            sA=sum(poolvals[i] for i in combo)
            d=sA/nA-(S-sA)/(N-nA); tot+=1
            if abs(d)>=abs(obs)-1e-9: hit+=1
        return obs,hit/tot,tot
    for pair in [("periphery","core"),("sterolGT","core")]:
        obs,p,tot=permtest(*pair)
        print(f"PERM {pair[0]} vs {pair[1]}: diff={obs:+.3f} events/gene, p={p:.4f} (exact, {tot} label assignments)")
if __name__=="__main__": main()
