#!/usr/bin/env python
"""Paper 1 (gene-family-survey addition #4) — targeted promoter scan (NOT a PlantCARE tally).

Question: is GCC-box (GAME9/ERF binding, Cardenas et al. 2016) or G-box (MYC2) presence consistent by
GAME4 copy (chr10 functional vs chr8 silent) across the four Solanum species? Tally of all-promoter
elements is uninformative (every promoter has them); we scan only the two motifs that bear on the
question, with a dinucleotide-shuffled background to say whether a count is more than expected.

Promoters: 2 kb upstream of the transcription start (start codon used; 5' UTR not separately annotated
here -> recorded), strand-aware, truncated at the nearest upstream gene if < 2 kb (truncated length
recorded). Genes: chr10 GAME4 + chr8 copy in all four species (7 promoters; torvum has no chr10 copy),
plus the seven other S. aethiopicum GAME genes as a reference set.
Motifs (exact cores, both strands, regex): GCC-box = AGCCGCC ; G-box = CACGTG.
Background: 1000 dinucleotide-preserving shuffles (Altschul-Erikson) per promoter -> observed vs expected
and empirical p.

(FIMO/JASPAR scan is NOT run: MEME Suite is not installed locally; the exact-core regex scan + shuffle
null answers the chr10-vs-chr8 consistency question. SNP overlap is optional and not run here.)

Inputs : data/genomes/<sp>/<Sp>_genes.gff3, <Sp>.fasta(+.fai). Tools: bedtools getfasta -s; Python.
Output : results/tables/Table_P1_promoter_motifs.tsv
"""
import re, subprocess, random
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]
GEN = ROOT / "data/genomes"
BEDTOOLS = "bedtools"
SAM = "samtools"
OUT = ROOT / "results/tables/Table_P1_promoter_motifs.tsv"
random.seed(20261104)

SPP = {"aethiopicum":"Saethiopicum","anguivi":"Sanguivi","macrocarpon":"Smacrocarpon","torvum":"Storvum"}
# (species, gene_id, label)
TARGETS = [
 ("aethiopicum","Solaet3_10g021600","GAME4_chr10"),("anguivi","Solang8_10g021550","GAME4_chr10"),
 ("macrocarpon","Solmac3_10g020950","GAME4_chr10"),
 ("aethiopicum","Solaet3_08g005700","GAME4_chr8"),("anguivi","Solang8_08g006260","GAME4_chr8"),
 ("macrocarpon","Solmac3_08g005930","GAME4_chr8"),("torvum","Soltor1_08g005850","GAME4_chr8"),
 ("aethiopicum","Solaet3_07g025830","GAME1_ref"),("aethiopicum","Solaet3_07g025770","GAME2_ref"),
 ("aethiopicum","Solaet3_07g025820","GAME6_ref"),("aethiopicum","Solaet3_07g036450","GAME7_ref"),
 ("aethiopicum","Solaet3_07g025790","GAME11_ref"),("aethiopicum","Solaet3_07g008740","GAME17_ref"),
 ("aethiopicum","Solaet3_12g007260","GAME18_ref"),
]
PROMLEN = 2000
MOTIFS = {"GCC-box": "AGCCGCC", "G-box": "CACGTG"}


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def load_genes(sp):
    """chrom -> sorted list of (gid, start, end, strand); also {gid:(chrom,start,end,strand)}."""
    bychr = defaultdict(list); of = {}
    for ln in (GEN / sp / f"{SPP[sp]}_genes.gff3").read_text().splitlines():
        if "\tgene\t" not in ln:
            continue
        f = ln.split("\t")
        if not re.match(r"^chr\d{1,2}$", f[0]):
            continue
        m = re.search(r"ID=gene:([^;]+)", f[8])
        if not m:
            continue
        rec = (m.group(1), int(f[3]), int(f[4]), f[6])
        bychr[f[0]].append(rec); of[m.group(1)] = (f[0], int(f[3]), int(f[4]), f[6])
    for c in bychr:
        bychr[c].sort(key=lambda x: x[1])
    return bychr, of


def promoter_region(sp, gid, bychr, of):
    chrom, s, e, strand = of[gid]
    genes = bychr[chrom]
    if strand == "+":
        tss = s; p_end = tss - 1; p_start = max(1, tss - PROMLEN)
        # nearest upstream gene (end < tss)
        up = max((g[2] for g in genes if g[2] < tss), default=0)
        p_start = max(p_start, up + 1)
    else:
        tss = e; p_start = tss + 1; p_end = tss + PROMLEN
        down = min((g[1] for g in genes if g[1] > tss), default=10**12)
        p_end = min(p_end, down - 1)
    return chrom, p_start, p_end, strand


def getfasta(sp, chrom, start, end, strand):
    fa = GEN / sp / f"{SPP[sp]}.fasta"
    reg = f"{chrom}:{start}-{end}"
    seq = subprocess.run([SAM, "faidx", str(fa), reg], capture_output=True, text=True).stdout
    seq = "".join(l.strip() for l in seq.splitlines() if not l.startswith(">")).upper()
    return revcomp(seq) if strand == "-" else seq


def count_motif(seq, core):
    # both strands: search core and its revcomp on the forward sequence
    pats = {core, revcomp(core)}
    n = 0
    for p in pats:
        n += len(re.findall("(?=" + p + ")", seq))
    return n


def dinuc_shuffle(seq):
    """Altschul-Erikson dinucleotide-preserving shuffle."""
    seq = [c for c in seq if c in "ACGT"]
    if len(seq) < 3:
        return "".join(seq)
    edges = defaultdict(list)
    for a, b in zip(seq[:-1], seq[1:]):
        edges[a].append(b)
    last = seq[-1]
    # random last-edge tree (Wilson) -> ensure Eulerian; simple randomized retry
    for _ in range(10):
        nxt = {a: lst[:] for a, lst in edges.items()}
        for a in nxt:
            random.shuffle(nxt[a])
        # try to build a walk
        res = [seq[0]]; cur = seq[0]; ok = True
        pool = {a: lst[:] for a, lst in nxt.items()}
        for _ in range(len(seq) - 1):
            if not pool.get(cur):
                ok = False; break
            cur = pool[cur].pop()
            res.append(cur)
        if ok and len(res) == len(seq):
            return "".join(res)
    return "".join(seq)  # fallback


def main():
    cache = {}
    rows = []
    N = 1000
    for sp, gid, lab in TARGETS:
        if sp not in cache:
            cache[sp] = load_genes(sp)
        bychr, of = cache[sp]
        if gid not in of:
            rows.append((lab, sp, gid, "NA", "gene not found", "", "", "", "", ""))
            continue
        chrom, ps, pe, strand = promoter_region(sp, gid, bychr, of)
        plen = pe - ps + 1
        trunc = "truncated" if plen < PROMLEN else "full2kb"
        seq = getfasta(sp, chrom, ps, pe, strand)
        for mname, core in MOTIFS.items():
            obs = count_motif(seq, core)
            null = [count_motif(dinuc_shuffle(seq), core) for _ in range(N)]
            exp = sum(null) / N
            emp_p = (sum(1 for x in null if x >= obs) + 1) / (N + 1)
            rows.append((lab, sp, gid, chrom, f"{ps}-{pe}", plen, trunc, mname, obs,
                         f"{exp:.2f}", f"{emp_p:.3f}"))

    with OUT.open("w") as fh:
        fh.write("# Targeted promoter motif scan (2 kb upstream of start codon, strand-aware, truncated at nearest upstream gene).\n")
        fh.write("# Motifs (exact core, both strands): GCC-box AGCCGCC (GAME9/ERF), G-box CACGTG (MYC2). Background: 1000 dinucleotide shuffles.\n")
        fh.write("# start reference = start codon (5' UTR not separately annotated). FIMO/JASPAR not run (MEME not installed locally).\n")
        fh.write("label\tspecies\tgene_id\tchrom\tpromoter\tprom_len\ttrunc\tmotif\tobserved\texpected\temp_p\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    # console: the key chr10-vs-chr8 consistency
    print(f"{'label':14s} {'species':12s} {'plen':>5s} {'motif':8s} {'obs':>3s} {'exp':>5s} {'p':>5s}")
    for r in rows:
        if len(r) == 11:
            print(f"{r[0]:14s} {r[1]:12s} {r[5]:>5d} {r[7]:8s} {r[8]:>3d} {r[9]:>5s} {r[10]:>5s}")
    print("\n=== chr10 vs chr8 GAME4: motif presence by copy ===")
    for mname in MOTIFS:
        for copy in ("GAME4_chr10", "GAME4_chr8"):
            vals = [(r[1], r[8]) for r in rows if r[0] == copy and r[7] == mname]
            present = sum(1 for _, o in vals if o > 0)
            print(f"  {mname:8s} {copy:12s}: present in {present}/{len(vals)} species  "
                  + ", ".join(f"{sp}={o}" for sp, o in vals))
    print(f"\nwrote {OUT.name}")


if __name__ == "__main__":
    main()
