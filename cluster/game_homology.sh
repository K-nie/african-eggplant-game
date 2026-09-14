#!/bin/bash
# Map GAME/SGT tomato references onto the eggplant-clade proteomes: DIAMOND blastp
# vs a combined 4-species DB, assign each hit's species by header prefix and its
# orthogroup via Orthogroups.tsv, then tabulate per-species copy number for every
# GAME-seeded orthogroup. Species prefixes: Solaet3/Solang8/Solmac3/Soltor1.
set -euo pipefail
B=/home/glbrc.org/narhmadey/projects/eggplant
DIAMOND=/home/glbrc.org/narhmadey/.conda/envs/myconote_diamond/bin/diamond
PY=/home/glbrc.org/narhmadey/.conda/envs/phylo_env/bin/python
PROT=$B/orthology/proteomes
OG=$B/orthology/Orthogroups.tsv
GC=$B/orthology/Orthogroups.GeneCount.tsv
REF=$B/game/ref/game_refs.faa
OUT=$B/game/out; mkdir -p "$OUT"
W=$B/game/work; mkdir -p "$W"
T="${OMP_NUM_THREADS:-4}"

cat "$PROT"/aethiopicum.fa "$PROT"/anguivi.fa "$PROT"/macrocarpon.fa "$PROT"/torvum.fa > "$W/all.faa"
"$DIAMOND" makedb --in "$W/all.faa" -d "$W/all" --quiet
"$DIAMOND" blastp -q "$REF" -d "$W/all" -p "$T" --quiet \
    --outfmt 6 qseqid sseqid pident length evalue bitscore qcovhsp \
    -k 25 --evalue 1e-20 --id 30 --query-cover 50 -o "$OUT/game_diamond.tsv"

"$PY" - "$OUT/game_diamond.tsv" "$OG" "$GC" "$OUT" <<'PY'
import sys, collections
hits_f, og_f, gc_f, out = sys.argv[1:5]
pref={"Solaet3":"aethiopicum","Solang8":"anguivi","Solmac3":"macrocarpon","Soltor1":"torvum"}
# gene -> orthogroup
g2og={}
for line in open(og_f):
    p=line.rstrip("\n").split("\t")
    og=p[0]
    if og=="Orthogroup": continue
    for cell in p[1:]:
        for g in cell.replace(",", " ").split():
            g2og[g]=og
# genecount per OG
gc={}
gch=None
for line in open(gc_f):
    p=line.rstrip("\n").split("\t")
    if p[0]=="Orthogroup": gch=p; continue
    gc[p[0]]=dict(zip(gch[1:5], p[1:5]))
# parse hits: best hit per (ref_gene, target gene) already; collect species+OG
seed=collections.defaultdict(set)      # og -> set(ref genes)
besthit=collections.defaultdict(dict)  # (refgene,species) -> (target,pident,evalue)
with open(f"{out}/game_hits.tsv","w") as fh:
    fh.write("ref_gene\ttarget\tspecies\tpident\tevalue\torthogroup\n")
    for line in open(hits_f):
        q,s,pid,ln,ev,bit,qc=line.rstrip("\n").split("\t")
        refg=q.split("|")[0]
        sp=pref.get(s.split("_")[0],"?")
        og=g2og.get(s,"NA")
        fh.write(f"{refg}\t{s}\t{sp}\t{pid}\t{ev}\t{og}\n")
        if og!="NA": seed[og].add(refg)
# per-OG copy number table
with open(f"{out}/game_og_copynumber.tsv","w") as fo:
    fo.write("orthogroup\tseeded_by\taethiopicum\tanguivi\tmacrocarpon\ttorvum\n")
    for og in sorted(seed):
        c=gc.get(og,{})
        fo.write("{}\t{}\t{}\t{}\t{}\t{}\n".format(
            og, ",".join(sorted(seed[og])),
            c.get("aethiopicum","?"),c.get("anguivi","?"),
            c.get("macrocarpon","?"),c.get("torvum","?")))
        print(og, sorted(seed[og]), c)
print("GAME-seeded orthogroups:", len(seed))
PY
echo "DONE_GAME_HOMOLOGY $(date)"
