#!/usr/bin/env python3
"""Within-species coding conservation (9 extra S. aethiopicum genomes): DIAMOND
best-hit of the aeth reference protein vs each accession proteome. Mirrors
results/phase1_newgenes/GAME31/GAME31.within_species.tsv.
Usage: within_species.py GENE AETH_GENE_ID [AETH_PROTEIN_FASTA_OPTIONAL]"""
import subprocess, sys, os, glob, tempfile
from Bio import SeqIO

BASE="."
WS="scratch/ws2"
DIAMOND=os.path.expanduser("~/miniconda3/bin/diamond")
PROT=f"{BASE}/data/proteomes/aethiopicum.fa"

gene=sys.argv[1]; aeth_id=sys.argv[2]
outdir=f"{BASE}/results/phase1_newgenes/{gene}"; os.makedirs(outdir,exist_ok=True)

# get the aeth reference protein
qseq=None
for r in SeqIO.parse(PROT,"fasta"):
    if r.id.split(".")[0]==aeth_id or r.id.startswith(aeth_id):
        qseq=str(r.seq); qname=r.id; break
if qseq is None: sys.exit(f"{aeth_id} not in {PROT}")
reflen=len(qseq)
qf=tempfile.NamedTemporaryFile("w",suffix=".faa",delete=False)
qf.write(f">{aeth_id}\n{qseq}\n"); qf.close()

rows=[]
for d in sorted(glob.glob(f"{WS}/Saet_*")):
    acc=os.path.basename(d)
    prot=glob.glob(f"{d}/*proteins.fasta")[0]
    with tempfile.TemporaryDirectory() as td:
        db=f"{td}/db"
        subprocess.run([DIAMOND,"makedb","--in",prot,"--db",db],
                       stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=True)
        out=subprocess.run([DIAMOND,"blastp","--query",qf.name,"--db",db,
                            "--outfmt","6","qseqid","sseqid","pident","length","mismatch","gapopen",
                            "--max-target-seqs","1","--more-sensitive","-e","1e-10","--quiet"],
                           capture_output=True,text=True).stdout.strip()
    if out:
        f=out.split("\n")[0].split("\t")
        rows.append((acc,f[1],f[2],f[3],f[4],f[5]))
    else:
        rows.append((acc,"NO_HIT","0","0","0","0"))

tsv=f"{outdir}/{gene}.within_species.tsv"
with open(tsv,"w") as fh:
    fh.write("accession\tbest_hit\tpident\taln_len\tref_len\tmismatch\tgaps\n")
    for acc,sid,pid,al,mm,go in rows:
        fh.write(f"{acc}\t{sid}\t{pid}\t{al}\t{reflen}\t{mm}\t{go}\n")
print(f"# {gene} within-species (ref {aeth_id}, {reflen} aa)")
pids=[]
for acc,sid,pid,al,mm,go in rows:
    print(f"{acc}\t{sid}\t{pid}%\tmm={mm}")
    try: pids.append(float(pid))
    except: pass
if pids: print(f"# identity range: {min(pids):.1f}-{max(pids):.1f}%")
os.unlink(qf.name)
