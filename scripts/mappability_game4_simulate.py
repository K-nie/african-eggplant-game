#!/usr/bin/env python3
"""Mappability of the two GAME4-labelled S. aethiopicum copies (chr8 Solaet3_08g005700,
chr10 Solaet3_10g021600).

Simulates paired-end RNA-seq reads from each spliced transcript (GFF exons) at 20x,
maps them to the S. aethiopicum genome with the SAME minimap2 command used for the real
leaf/fruit libraries (scripts/59_game4_identity.py: `minimap2 -t 12 -ax sr <genome> R1 R2`,
minimap2 2.28-r1209), and classifies every read's primary alignment as: true locus,
the other copy, elsewhere, or unmapped; MAPQ>=20 is the same filter the real coverage
used (samtools view -q 20).

Read lengths 100 and 150 bp plus 251 bp (the real libraries' length);
two error models: error-free and uniform 0.3% substitutions. Seed 20261207.
Outputs -> results/mappability_game4/
"""
import random, subprocess, re, csv, gzip, os, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/mappability_game4"; OUT.mkdir(parents=True, exist_ok=True)
GENOME = ROOT / "data/genomes/aethiopicum/Saethiopicum.fasta"
GFF = ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"
GENES = {"chr8": "Solaet3_08g005700", "chr10": "Solaet3_10g021600"}
DEPTH, SEED = 20, 20261207
FRAG_MEAN, FRAG_SD = 350, 50          # insert size (fragment) for paired-end simulation
READ_LENS = [100, 150, 251]
ERR = {"errorfree": 0.0, "sub0.3pct": 0.003}
COMP = str.maketrans("ACGTN", "TGCAN")

def load_genome():
    seqs, name, buf = {}, None, []
    for ln in open(GENOME):
        if ln.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name = ln[1:].split()[0]; buf = []
        else:
            buf.append(ln.strip().upper())
    if name: seqs[name] = "".join(buf)
    return seqs

def gene_model(gid):
    exons, span = [], None
    for ln in open(GFF):
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9 or gid not in f[8]:
            continue
        if f[2] == "gene":
            span = (f[0], int(f[3]), int(f[4]), f[6])
        if f[2] == "exon" and f"mRNA:{gid}.1" in f[8]:
            exons.append((int(f[3]), int(f[4])))
    return span, sorted(exons)

def mutate(s, rate, rng):
    if rate == 0: return s
    s = list(s)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)

def main():
    rng0 = random.Random(SEED)
    g = load_genome()
    models, tx = {}, {}
    for copy, gid in GENES.items():
        span, exons = gene_model(gid)
        chrom, strand = span[0], span[3]
        seq = "".join(g[chrom][s - 1:e] for s, e in exons)
        if strand == "-":
            seq = seq.translate(COMP)[::-1]
        models[copy] = span; tx[copy] = seq
        with open(OUT / f"{gid}_transcript.fa", "w") as fh:
            fh.write(f">{gid}.1 spliced exons ({len(exons)} exons, {len(seq)} bp)\n{seq}\n")
    rows = []
    for rl in READ_LENS:
        for ename, rate in ERR.items():
            rng = random.Random(f"{SEED}-{rl}-{ename}")
            tag = f"rl{rl}_{ename}"
            r1 = open(OUT / f"{tag}_R1.fq", "w"); r2 = open(OUT / f"{tag}_R2.fq", "w")
            for copy, seq in tx.items():
                L = len(seq); npairs = round(DEPTH * L / (2 * rl))
                for k in range(npairs):
                    flen = max(rl, min(L, int(rng.gauss(FRAG_MEAN, FRAG_SD))))
                    st = rng.randint(0, L - flen)
                    frag = seq[st:st + flen]
                    a = mutate(frag[:rl], rate, rng)
                    b = mutate(frag[-rl:].translate(COMP)[::-1], rate, rng)
                    q = "I" * rl
                    name = f"{copy}|{k}"
                    r1.write(f"@{name}/1\n{a}\n+\n{q[:len(a)]}\n")
                    r2.write(f"@{name}/2\n{b}\n+\n{q[:len(b)]}\n")
            r1.close(); r2.close()
            sam = OUT / f"{tag}.sam"
            cmd = f"minimap2 -t 12 -ax sr {GENOME} {OUT/(tag+'_R1.fq')} {OUT/(tag+'_R2.fq')} > {sam} 2>> {OUT/'minimap2.err'}"
            subprocess.run(cmd, shell=True, check=True)
            counts = {}
            for ln in open(sam):
                if ln.startswith("@"): continue
                f = ln.split("\t"); flag = int(f[1])
                if flag & 0x900: continue                     # primary alignments only
                src = f[0].split("|")[0]
                c = counts.setdefault(src, dict(n=0, true_any=0, true_q20=0, other_any=0,
                                                other_q20=0, else_any=0, else_q20=0, unmapped=0))
                c["n"] += 1
                if flag & 0x4:
                    c["unmapped"] += 1; continue
                chrom, pos, mapq = f[2], int(f[3]), int(f[4])
                def on(cp):
                    ch, s, e, _ = models[cp]; return chrom == ch and s - 500 <= pos <= e + 500
                other = "chr10" if src == "chr8" else "chr8"
                kind = "true" if on(src) else ("other" if on(other) else "else")
                c[f"{kind}_any"] += 1
                if mapq >= 20: c[f"{kind}_q20"] += 1
            for src in ("chr8", "chr10"):
                c = counts[src]; n = c["n"]
                rows.append(dict(copy=f"{src} {GENES[src]}", read_len=rl, errors=ename, reads=n,
                                 true_locus_q20=round(c["true_q20"]/n, 4), true_locus_any=round(c["true_any"]/n, 4),
                                 other_copy_any=round(c["other_any"]/n, 4), other_copy_q20=round(c["other_q20"]/n, 4),
                                 elsewhere_any=round(c["else_any"]/n, 4), elsewhere_q20=round(c["else_q20"]/n, 4),
                                 unmapped=round(c["unmapped"]/n, 4)))
            os.remove(sam)
    with open(OUT / "mappability_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    for r in rows: print(r)

if __name__ == "__main__":
    main()
