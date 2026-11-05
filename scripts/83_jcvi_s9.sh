#!/bin/bash
# Paper 1 S9 Fig — S. aethiopicum vs tomato ITAG4.0 dual-synteny (karyotype) via JCVI/MCscan.
# Uses the MCScanX run: aeth.bed, tomato.bed, aeth.tomato.anchors (prepared from at.gff/at.collinearity).
# Grey background = all collinear blocks; the 12 pathway loci drawn in colour (chr10 GAME4->tom12 blue;
# chr8 copy->tom8, GAME17->tom4, GAME18->tom5 red; other loci dark grey).
set -euo pipefail
JPY=$HOME/miniconda3/envs/jcvi3/bin/python
ANA=<repo>
J=/private/tmp/claude-501/-Users-black-einstein-Desktop-Other-Projects-AFRICAN-EGGPLANT/a334bdc4-187c-4173-820a-b8a8f92c1526/scratchpad/jcvi_s9
cd "$J"

# 1. full .simple (grey background blocks)
$JPY -m jcvi.compara.synteny simple aeth.tomato.anchors aeth.tomato.simple

# 2. highlighted .simple: the 12 loci as single-gene blocks, colour-prefixed
$ANA/../../../../usr/bin/true 2>/dev/null || true
$HOME/miniconda3/envs/eggplant-phase1/bin/python - <<PY
links="$ANA/docs/manuscript/tbtools_inputs/synteny/highlight_links.txt"
red={"GAME4 chr8 copy","GAME17","GAME18"}
blue={"GAME4 (chr10)"}
out=open("$J/aeth.tomato.highlight.simple","w")
for ln in open(links):
    if ln.startswith(("#","aeth_gene")): continue
    f=ln.rstrip("\n").split("\t")
    ag,lab,cls,col,nt,nc,st,sc=f[:8]
    if st=="NA": continue
    pre = "b*" if lab in blue else ("r*" if lab in red else "")
    # .simple block: geneA1 geneA2 geneB1 geneB2 size orientation (single-gene block)
    out.write(f"{pre}{ag}\t{ag}\t{st}\t{st}\t1\t+\n")
out.close()
print("highlight.simple written")
PY

# 3. seqids: aeth chr1-12 (top), tomato SL4.0ch01-12 (bottom)
printf "chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12\n" > seqids
printf "SL4.0ch01,SL4.0ch02,SL4.0ch03,SL4.0ch04,SL4.0ch05,SL4.0ch06,SL4.0ch07,SL4.0ch08,SL4.0ch09,SL4.0ch10,SL4.0ch11,SL4.0ch12\n" >> seqids

# 4. layout: two tracks + grey background edge + coloured highlight edge
cat > layout <<EOF
# y, xstart, xend, rotation, color, label, va, bed
 .65, .08, .92, 0, , S. aethiopicum, top, aeth.bed
 .35, .08, .92, 0, , Solanum lycopersicum (tomato), bottom, tomato.bed
# edges
e, 0, 1, aeth.tomato.simple
e, 0, 1, aeth.tomato.highlight.simple
EOF

# 5. render
$JPY -m jcvi.graphics.karyotype seqids layout --format=pdf --outfile "$ANA/results/figures/S9_jcvi_synteny.pdf" 2>&1 | tail -3
echo "jcvi version: $($JPY -c 'import jcvi;print(jcvi.__version__)')"
ls -la "$ANA/results/figures/S9_jcvi_synteny.pdf"
