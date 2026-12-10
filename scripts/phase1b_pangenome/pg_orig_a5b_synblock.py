"""S24/A5b syn_block_class column, ORIGINAL code (session 2026-11-15 21:51:48 UTC, recovered verbatim from the run
transcript; committed in b6b45ae without its script). A6 gene->first-block map over the committed aeth<->tomato
collinearity, block class from Table_A5d. Run with cwd = analysis root."""
import re,csv,io,collections
bcls={l.split("\t")[0]:l.split("\t")[3].strip() for l in open("results/phase1b_pangenome/Table_A5d_block_ks.tsv") if not l.startswith(("#","block\t"))}
# A6 gene->block map (first block in collinearity) = the one that produced 358
g2b={};cur=None;cross=False
for line in open("docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity"):
    m=re.match(r"## Alignment (\d+):.* (\w+)&(\w+)",line)
    if m: cur=m.group(1);cross=("sl" in m.group(3) and m.group(2).startswith("ae")) or ("sl" in m.group(2) and m.group(3).startswith("ae"));continue
    if not cross: continue
    am=re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)",line)
    if am:
        for g in (am.group(1),am.group(2)):
            if g.startswith("Solaet3"): g2b.setdefault(g,cur)   # FIRST block (A6 logic)
def a6class(g): return bcls.get(g2b.get(g),"NA")
# rewrite S24 syn_block_class using A6 map; strip the previous (S23-join) column i added
lines=open("results/phase1b_pangenome/Table_A5b_label_choice.tsv").read().split("\n")
out=[];north=0;nmis=0
for l in lines:
    if l.startswith("#"): out.append(l); continue
    f=l.split("\t")
    # remove any previously-appended syn_block_class (last col) to avoid double
    if f and f[0]=="label":
        if f[-1]=="syn_block_class": f=f[:-1]
        out.append("\t".join(f)+"\tsyn_block_class"); continue
    if len(f)>2 and l.strip():
        if f[-1] in ("ORTHOLOGOUS","PARALOGOUS","NA_not_in_a_Ks_block"): f=f[:-1]  # drop prior
        cl=a6class(f[2]); out.append("\t".join(f)+"\t"+cl)
        if f[6]=="True":
            nmis+=1
            if cl=="ORTHOLOGOUS": north+=1
    else: out.append(l)
open("results/phase1b_pangenome/Table_A5b_label_choice.tsv","w").write("\n".join(out))
print(f"syn_block_class (A6 gene->first-block map): mismatches {nmis}, ORTHOLOGOUS {north}")
