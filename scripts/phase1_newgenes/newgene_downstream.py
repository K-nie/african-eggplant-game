#!/usr/bin/env python3
"""Phase-1 new-gene downstream (template = GAME31): from a 4-taxon ortholog set
(one gene per species, synteny-anchored), build a validated codon alignment and
run HyPhy BUSTED / RELAX / aBSREL (Test = aeth+mac, the domesticated branches),
plus protein Fitch on (((aeth,ang),mac),tor). Mirrors results/phase1_newgenes/GAME31.

Usage: newgene_downstream.py GENE aeth=<id> ang=<id> mac=<id> tor=<id>
IDs are gene IDs without isoform suffix (e.g. Solaet3_06g020000)."""
import subprocess, sys, os, re
from Bio import SeqIO
from Bio.Seq import Seq

BASE = "."
CDS = {
 "aeth": f"{BASE}/data/genomes/aethiopicum/Saethiopicum_cds.fasta",
 "ang":  f"{BASE}/data/genomes/anguivi/Sanguivi_cds.fasta",
 "mac":  f"{BASE}/data/genomes/macrocarpon/Smacrocarpon_cds.fasta",
 "tor":  f"{BASE}/data/genomes/torvum/Storvum_cds.fasta",
}
SPMAP = {"aeth":"aethiopicum","ang":"anguivi","mac":"macrocarpon","tor":"torvum"}
MAFFT="/opt/homebrew/bin/mafft"
PAL2NAL=os.path.expanduser("~/miniconda3/envs/eggplant-phase1/bin/pal2nal.pl")
HYPHY=os.path.expanduser("~/miniconda3/envs/eggplant-phase1/bin/hyphy")

def load_cds(path):
    d={}
    for r in SeqIO.parse(path,"fasta"):
        # header mRNA:<gene>.<iso>
        m=re.match(r"(?:mRNA:)?(.+?)\.(\d+)$", r.id)
        if m:
            gene=m.group(1); iso=int(m.group(2))
            if gene not in d or iso < d[gene][0]:
                d[gene]=(iso,str(r.seq))
    return {k:v[1] for k,v in d.items()}

def main():
    gene=sys.argv[1]
    orth={}
    for a in sys.argv[2:]:
        sp,gid=a.split("="); orth[sp]=gid
    outdir=f"{BASE}/results/phase1_newgenes/{gene}"
    os.makedirs(outdir,exist_ok=True)
    os.chdir(outdir)

    pep={}; cds={}
    for sp in ["aeth","ang","mac","tor"]:
        gid=orth[sp]
        allcds=load_cds(CDS[sp])
        if gid not in allcds:
            sys.exit(f"CDS not found for {sp} {gid}")
        seq=allcds[gid]
        cds[sp]=seq
        pep[sp]=str(Seq(seq).translate()).rstrip("*")

    FULL={"aeth":"aethiopicum","ang":"anguivi","mac":"macrocarpon","tor":"torvum"}
    # write pep + cds (renamed to full species names, GAME31 convention)
    with open(f"{gene}.pep.faa","w") as fh:
        for sp in ["aeth","ang","mac","tor"]: fh.write(f">{FULL[sp]}\n{pep[sp]}\n")
    with open(f"{gene}.cds.fna","w") as fh:
        for sp in ["aeth","ang","mac","tor"]: fh.write(f">{FULL[sp]}\n{cds[sp]}\n")

    # align protein
    subprocess.run([MAFFT,"--auto",f"{gene}.pep.faa"],stdout=open(f"{gene}.pep.aln.faa","w"),
                   stderr=subprocess.DEVNULL,check=True)
    # pal2nal -> codon alignment (fasta)
    with open(f"{gene}.pal2nal.err","w") as er:
        cp=subprocess.run(["perl",PAL2NAL,f"{gene}.pep.aln.faa",f"{gene}.cds.fna","-output","fasta"],
                       stdout=open(f"{gene}.codon.fasta","w"),stderr=er)
    # validation
    val={}
    for sp in ["aeth","ang","mac","tor"]:
        s=cds[sp]
        val[sp]=dict(mult3=(len(s)%3==0),
                     internal_stop=("*" in str(Seq(s).translate())[:-1]),
                     translates=(str(Seq(s).translate()).rstrip("*")==pep[sp]))
    codon_ok=os.path.getsize(f"{gene}.codon.fasta")>0
    print("=== CDS validation ===")
    for sp in ["aeth","ang","mac","tor"]:
        print(sp, orth[sp], "len",len(cds[sp]), val[sp])
    print("codon alignment non-empty:",codon_ok)

    # trees (full species names, Test = aethiopicum+macrocarpon, GAME31 convention)
    open(f"{gene}.nwk","w").write("((aethiopicum,anguivi),macrocarpon,torvum);\n")
    open(f"{gene}.relax.nwk","w").write("((aethiopicum{Test},anguivi),macrocarpon{Test},torvum);\n")

    if not codon_ok:
        print("!!! codon alignment empty; skipping HyPhy"); return

    # HyPhy
    env=os.environ.copy()
    def run_hyphy(method,args,log):
        with open(log,"w") as lg:
            subprocess.run([HYPHY,method]+args,stdout=lg,stderr=subprocess.STDOUT,env=env)
    print("=== running HyPhy BUSTED / RELAX / aBSREL ===")
    run_hyphy("BUSTED",["--alignment",f"{gene}.codon.fasta","--tree",f"{gene}.relax.nwk",
                        "--branches","Test","--output",f"{gene}.BUSTED.json"],f"{gene}.busted.err")
    run_hyphy("RELAX",["--alignment",f"{gene}.codon.fasta","--tree",f"{gene}.relax.nwk",
                       "--test","Test","--output",f"{gene}.RELAX.json"],f"{gene}.relax.err")
    run_hyphy("aBSREL",["--alignment",f"{gene}.codon.fasta","--tree",f"{gene}.relax.nwk",
                        "--branches","Test","--output",f"{gene}.ABSREL.json"],f"{gene}.absrel.err")
    print("HyPhy done; JSONs written to",outdir)

if __name__=="__main__":
    main()
