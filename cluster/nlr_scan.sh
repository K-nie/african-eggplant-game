#!/bin/bash
# NLR repertoire: hmmsearch NB-ARC (PF00931) + TIR/RPW8/LRR domains against each
# proteome (Pfam gathering thresholds). NB-ARC-bearing proteins = NLR candidates;
# classify TNL (has TIR), RNL (has RPW8), else CNL/other. Emits per-species counts
# and per-gene domain-architecture assignments.
set -euo pipefail
B=/home/glbrc.org/narhmadey/projects/eggplant
HMMSEARCH=/home/glbrc.org/narhmadey/.conda/envs/myconote/bin/hmmsearch
PY=/home/glbrc.org/narhmadey/.conda/envs/phylo_env/bin/python
HMM=$B/nlr/hmm
PROT=$B/orthology/proteomes
OUT=$B/nlr/out; mkdir -p "$OUT"
T="${OMP_NUM_THREADS:-4}"

declare -A DOM=( [NB-ARC]=PF00931 [TIR]=PF01582 [RPW8]=PF05659 [LRR1]=PF00560 [LRR4]=PF12799 [LRR8]=PF13855 )

for sp in aethiopicum anguivi macrocarpon torvum; do
    for d in "${!DOM[@]}"; do
        "$HMMSEARCH" --cut_ga --cpu "$T" --domtblout "$OUT/${sp}.${d}.domtbl" \
            "$HMM/${DOM[$d]}.hmm" "$PROT/${sp}.fa" >/dev/null
    done
done

"$PY" - "$OUT" <<'PY'
import sys, glob, os, collections
out = sys.argv[1]
species = ["aethiopicum","anguivi","macrocarpon","torvum"]
doms = ["NB-ARC","TIR","RPW8","LRR1","LRR4","LRR8"]
def genes(sp, d):
    p=f"{out}/{sp}.{d}.domtbl"; g=set()
    if not os.path.exists(p): return g
    for line in open(p):
        if line.startswith("#"): continue
        g.add(line.split()[0])
    return g
rows=[]
counts=collections.defaultdict(lambda: collections.Counter())
with open(f"{out}/nlr_genes.tsv","w") as fg:
    fg.write("species\tgene\tclass\thas_TIR\thas_RPW8\thas_LRR\n")
    for sp in species:
        nbarc=genes(sp,"NB-ARC")
        tir=genes(sp,"TIR"); rpw8=genes(sp,"RPW8")
        lrr=genes(sp,"LRR1")|genes(sp,"LRR4")|genes(sp,"LRR8")
        for g in sorted(nbarc):
            hT=g in tir; hR=g in rpw8; hL=g in lrr
            cls = "TNL" if hT else ("RNL" if hR else "CNL/other")
            counts[sp][cls]+=1; counts[sp]["NLR_total"]+=1
            if hL: counts[sp]["NBARC+LRR"]+=1
            fg.write(f"{sp}\t{g}\t{cls}\t{int(hT)}\t{int(hR)}\t{int(hL)}\n")
with open(f"{out}/nlr_counts.tsv","w") as fc:
    fc.write("species\tNLR_total\tTNL\tRNL\tCNL_other\tNBARC_plus_LRR\n")
    for sp in species:
        c=counts[sp]
        fc.write(f"{sp}\t{c['NLR_total']}\t{c['TNL']}\t{c['RNL']}\t{c['CNL/other']}\t{c['NBARC+LRR']}\n")
        print(sp, dict(c))
PY
echo "DONE_NLR $(date)"
