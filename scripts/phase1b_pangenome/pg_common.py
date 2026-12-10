"""Shared helpers for the pangenome turnover analysis (2026-11-14)."""
import os, glob, re, subprocess
BASE="."
EXTR=f"{BASE}/data/pangenome_genomes/extracted"
DMNDDIR=f"{BASE}/data/pangenome_genomes/dmnd"
LONG=f"{BASE}/data/pangenome_genomes/longest"    # gene-level (longest isoform) proteomes
DMND=os.path.expanduser("~/miniconda3/bin/diamond")
MAFFT="/opt/homebrew/bin/mafft"
SPECIES=sorted(os.path.basename(p)[:-len("_proteins.fasta")] for p in glob.glob(f"{EXTR}/*_proteins.fasta"))
def parse_header(h):
    # >mRNA:GENEID.iso gene=gene:GENEID name=GENEID seq_id=CHR type=cds
    mrna=h.split()[0][1:]              # mRNA:GENEID.iso
    gene=None; chrom=None
    m=re.search(r"gene=gene:(\S+)",h);  gene=m.group(1) if m else mrna.replace("mRNA:","").rsplit(".",1)[0]
    c=re.search(r"seq_id=(\S+)",h);     chrom=c.group(1) if c else "?"
    return mrna, gene, chrom
def read_fasta(path):
    seqs={}; hdr=None; buf=[]
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if hdr is not None: seqs[hdr]="".join(buf)
                hdr=ln.rstrip("\n"); buf=[]
            else: buf.append(ln.strip())
    if hdr is not None: seqs[hdr]="".join(buf)
    return seqs
def gene_of(mrna_or_hdr):
    # accept raw diamond sseqid 'mRNA:GENEID.iso' or header
    s=mrna_or_hdr
    s=s.replace("mRNA:","")
    return s.rsplit(".",1)[0] if re.search(r"\.\d+$",s) else s
def build_longest():
    os.makedirs(LONG,exist_ok=True)
    for sp in SPECIES:
        out=f"{LONG}/{sp}.faa"
        if os.path.exists(out) and os.path.getsize(out)>0: continue
        best={}  # gene -> (len, mrna, chrom, seq)
        seqs=read_fasta(f"{EXTR}/{sp}_proteins.fasta")
        for hdr,seq in seqs.items():
            mrna,gene,chrom=parse_header(hdr)
            if gene not in best or len(seq)>best[gene][0]:
                best[gene]=(len(seq),mrna,chrom,seq)
        with open(out,"w") as o:
            for gene,(L,mrna,chrom,seq) in best.items():
                o.write(f">{gene} chr={chrom} iso={mrna}\n{seq}\n")
    return LONG
if __name__=="__main__":
    build_longest()
    for sp in SPECIES:
        n=sum(1 for _ in open(f"{LONG}/{sp}.faa") if _.startswith(">"))
        print(f"{sp}\t{n} genes")
