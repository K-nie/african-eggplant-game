#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Aggregate per-locus gene trees -> ASTRAL coalescent species tree, concatenate
# the per-locus alignments into a species-labeled supermatrix, and map gene- and
# site-concordance factors (gCF/sCF) onto the tree. Rooted on torvum.
set -euo pipefail
B=$PROJECT_DIR
E=$HOME/.conda/envs/phylo_env/bin
GT=$B/phylo/genetrees
OUT=$B/phylo/concord; mkdir -p "$OUT"

cat "$GT"/out/*.treefiles > "$OUT/sco_genetrees.tre"
ntrees=$(wc -l < "$OUT/sco_genetrees.tre")
echo "gene trees collected: $ntrees"

# coalescent species tree (weighted ASTRAL)
"$E/wastral" "$OUT/sco_genetrees.tre" > "$OUT/sco_astral.tre" 2> "$OUT/wastral.log"

# concatenate per-locus alignments into a 4-taxon species supermatrix
"$E/python" - "$GT/aln" "$OUT/supermatrix_true.fa" <<'PY'
import sys, glob, os
alndir, outfa = sys.argv[1], sys.argv[2]
pref = {"Solaet3":"aethiopicum","Solang8":"anguivi","Solmac3":"macrocarpon","Soltor1":"torvum"}
sp = list(pref.values())
cat = {s:[] for s in sp}
def readfa(p):
    d={}; name=None; buf=[]
    for line in open(p):
        if line.startswith(">"):
            if name: d[name]="".join(buf)
            name=line[1:].split()[0]; buf=[]
        else: buf.append(line.strip())
    if name: d[name]="".join(buf)
    return d
n=0
for aln in sorted(glob.glob(os.path.join(alndir,"*.aln"))):
    d=readfa(aln)
    bysp={}
    for h,s in d.items():
        p=h.split("_")[0]
        if p in pref: bysp[pref[p]]=s
    if len(bysp)!=4: continue
    L=len(next(iter(bysp.values())))
    if any(len(v)!=L for v in bysp.values()): continue
    for s in sp: cat[s].append(bysp[s])
    n+=1
with open(outfa,"w") as f:
    for s in sp:
        f.write(f">{s}\n{''.join(cat[s])}\n")
print(f"concatenated {n} loci; total length {sum(len(x) for x in cat[sp[0]])}", file=sys.stderr)
PY

# concordance factors on the ASTRAL topology
"$E/iqtree" -t "$OUT/sco_astral.tre" --gcf "$OUT/sco_genetrees.tre" \
    -s "$OUT/supermatrix_true.fa" --scf 100 -T AUTO --prefix "$OUT/concord" -redo \
    >/dev/null 2>&1 || echo "WARN: concordance step returned nonzero"

# root ASTRAL tree on torvum for presentation
"$E/python" - "$OUT/sco_astral.tre" "$OUT/sco_astral.rooted.tre" <<'PY'
import sys
try:
    from ete3 import Tree
    t=Tree(sys.argv[1]); t.set_outgroup("torvum"); t.write(outfile=sys.argv[2])
except Exception as e:
    open(sys.argv[2],"w").write(open(sys.argv[1]).read())
    print("root skipped:", e, file=sys.stderr)
PY
echo "DONE_CONCORD $(date)"
