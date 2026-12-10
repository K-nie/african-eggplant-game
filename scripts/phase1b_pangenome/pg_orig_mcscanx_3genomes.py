"""anguivi / macrocarpon / torvum synteny vs tomato, ORIGINAL recipe (session 2026-11-15 16:59, recovered from the
run transcript). Not an all-vs-all: MCScanX on gene-level best-bitscore pairs taken from the A5b DIAMOND 2.2.5
genome-vs-tomato hits (pg_orig_a5b_diamond.sh). Used by chains A and B only. Usage: python <this> <SC dir>"""
import re,os,subprocess,collections,glob,sys
ROOT="."; os.chdir(ROOT)
SC=sys.argv[1]
MCX="MCScanX"
strip=lambda s:re.sub(r"\.\d+$","",s)
def chrnum(seqid):  # SL4.0ch02->02 ; chr6->06 ; chr12->12
    m=re.search(r"(?:ch|chr)(\d+)",seqid) or re.search(r"(\d+)$",seqid)
    return f"{int(m.group(1)):02d}" if m else None
# tomato gff lines (sl##)
tom=[]
for line in open("data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff"):
    if "\tgene\t" not in line:continue
    f=line.split("\t");m=re.search(r"ID=gene:([^;]+)",f[8])
    if not m:continue
    cn=chrnum(f[0])
    if cn is None:continue
    tom.append((f"sl{cn}",strip(m.group(1)),f[3],f[4]))
GEN={"anguivi":("Sanguivi","ag"),"macrocarpon":("Smacrocarpon","mc"),"torvum":("Storvum","tv")}
for gname,(pref,code) in GEN.items():
    wd=f"{SC}/mcx_{gname}"; os.makedirs(wd,exist_ok=True)
    # gff: genome genes + tomato
    glines=[]
    for line in open(f"data/genomes/{gname}/{pref}_genes.gff3"):
        if "\tgene\t" not in line:continue
        f=line.split("\t");m=re.search(r"ID=gene:([^;]+)",f[8])
        if not m:continue
        cn=chrnum(f[0])
        if cn is None:continue
        glines.append((f"{code}{cn}",strip(m.group(1)),f[3],f[4]))
    with open(f"{wd}/{gname}.gff","w") as o:
        for tag,gid,s,e in glines+tom: o.write(f"{tag}\t{gid}\t{s}\t{e}\n")
    # blast from existing diamond (gene-level, m8 12-col)
    best=collections.defaultdict(lambda:(-1,None))
    for line in open(f"{SC}/diamond_{gname}_vs_tomato.tsv"):
        p=line.rstrip("\n").split("\t")  # qseqid sseqid bitscore pident length
        q=re.sub(r"\.\d+$","",re.sub(r"^mRNA:","",p[0])); s=re.sub(r"\.\d+\.\d+$|\.\d+$","",p[1]); bit=float(p[2])
        k=(q,s)
        if bit>best[k][0]: best[k]=(bit,line)
    with open(f"{wd}/{gname}.blast","w") as o:
        for (q,s),(bit,_) in best.items():
            o.write(f"{q}\t{s}\t100\t100\t0\t0\t0\t0\t0\t0\t1e-50\t{bit:.1f}\n")
    r=subprocess.run([MCX,f"{wd}/{gname}"],capture_output=True,text=True,timeout=1800)
    print(gname,"MCScanX done; collinearity lines:",
          sum(1 for _ in open(f"{wd}/{gname}.collinearity")) if os.path.exists(f"{wd}/{gname}.collinearity") else "NONE",
          "| stderr:",r.stderr[-120:])
print("ALL MCScanX DONE")
