#!/usr/bin/env python3
"""Check the S. macrocarpon GAME4 gene model (Solmac3_10g020950) against RNA-seq (2026-12-07).

Reads: SolPanGenomics S. macrocarpon libraries (BioProject PRJNA1073673, paired 101 bp), the first 1,500,000 read
pairs of runs SRR36193567 and SRR36193570 streamed from ENA. Reference: spliced transcripts (all exons incl. UTRs,
from the genome + GFF) of GAME4 and its seven closest S. macrocarpon paralogs (DIAMOND, incl. the chr8 copy
Solmac3_08g005930 at 73% identity), so that paralog reads are placed on their own transcript.
Mapping: minimap2 2.31 -ax sr; primary alignments with MAPQ >= 20 only.
Reported for GAME4: (1) at every CDS position where S. macrocarpon differs from S. aethiopicum (Table 6
alignment), the read bases (genome base / other); (2) reads spanning each exon-exon junction with >=10 aligned
bases on each side and no soft clip at the junction.
Writes results/game4_polarize/rnaseq_check.tsv and rnaseq_summary.txt."""
import subprocess, re, collections, pathlib, sys, os, shutil
ROOT = pathlib.Path(__file__).resolve().parents[1]; O = ROOT / "results/game4_polarize"; W = O / "_rnaseq"; W.mkdir(exist_ok=True)
BIN = os.path.dirname(shutil.which("samtools") or "samtools")  # tools are taken from PATH
G = ROOT / "data/genomes/macrocarpon"
GENES = ["Solmac3_10g020950", "Solmac3_08g005930", "Solmac3_08g019900", "Solmac3_08g019910", "Solmac3_06g018450",
         "Solmac3_12g023450", "Solmac3_12g023430", "Solmac3_01g023820"]
RUNS = ["SRR36193567", "SRR36193570"]   # SRR36193569 mate 2 could not be streamed completely (cut off over HTTPS and FTP)
NPAIRS = 1_500_000

def exons(gene, feat):
    seg = collections.defaultdict(list)
    for line in open(G / "Smacrocarpon_genes.gff3"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != feat: continue
        m = re.search(r"Parent=mRNA:([^;\s]+)", f[8])
        if m and m.group(1).startswith(gene + "."): seg[m.group(1)].append((f[0], int(f[3]), int(f[4]), f[6]))
    mid = max(seg, key=lambda k: sum(b - a + 1 for _, a, b, _ in seg[k]))
    return sorted(seg[mid], key=lambda x: x[1], reverse=seg[mid][0][3] == "-")
def faidx(reg):
    out = subprocess.run([f"{BIN}/samtools", "faidx", str(G / "Smacrocarpon.fasta"), reg], capture_output=True, text=True).stdout
    return "".join(out.split("\n")[1:]).upper()
def rc(s): return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
def splice(segs):
    s = "".join(faidx(f"{c}:{a}-{b}") for c, a, b, _ in segs)
    return rc(s) if segs[0][3] == "-" else s

ref = {}
for g in GENES: ref[g] = splice(exons(g, "exon"))
(W / "ref.fa").write_text("".join(f">{g}\n{s}\n" for g, s in ref.items()))
ex = exons(GENES[0], "exon"); cds = exons(GENES[0], "CDS"); assert ex[0][3] == "+"
utr5 = cds[0][1] - ex[0][1]                                      # 5' UTR length (+ strand, CDS starts in exon 1)
assert ref[GENES[0]][utr5:utr5 + 3] == "ATG"
junc = []; p = 0
for c, a, b, _ in ex[:-1]: p += b - a + 1; junc.append(p)       # transcript coordinate of each exon's last base

# reads
for r in RUNS:
    bam = W / f"{r}.bam"
    if bam.exists(): continue
    url = f"ftp://ftp.sra.ebi.ac.uk/vol1/fastq/{r[:6]}/0{r[-2:]}/{r}/{r}"   # FTP: the HTTPS stream was cut off repeatedly
    for m in (1, 2):
        fq = W / f"{r}_{m}.fq"
        if not fq.exists():
            subprocess.run(f"curl -s {url}_{m}.fastq.gz | gunzip -c 2>/dev/null | head -n {4 * NPAIRS} > {fq}", shell=True, check=True)
            n = sum(1 for _ in open(fq))
            if n != 4 * NPAIRS: fq.unlink(); raise SystemExit(f"{fq.name}: {n // 4} reads streamed, expected {NPAIRS}; rerun")
    subprocess.run(f"{BIN}/minimap2 -t 6 -ax sr {W/'ref.fa'} {W/f'{r}_1.fq'} {W/f'{r}_2.fq'} 2>/dev/null | "
                   f"{BIN}/samtools view -b -F 0x904 -q 20 - | {BIN}/samtools sort -o {bam} - && {BIN}/samtools index {bam}",
                   shell=True, check=True)

# differences mac vs aeth in the CDS (Table 6 alignment, no gaps)
aln = {}; h = None
for l in open(ROOT / "results/game_selection/_pathway/GAME4/GAME4.cds.fna"):
    l = l.strip()
    if l.startswith(">"): h = l[1:]; aln[h] = ""
    else: aln[h] += l.upper()
diff = [i for i, (x, y) in enumerate(zip(aln["macrocarpon"], aln["aethiopicum"])) if x != y]
assert ref[GENES[0]][utr5:utr5 + len(aln["macrocarpon"])] == aln["macrocarpon"]

rows = []; jsum = collections.Counter(); totreads = {}
for r in RUNS:
    bam = W / f"{r}.bam"
    totreads[r] = int(subprocess.run([f"{BIN}/samtools", "view", "-c", str(bam), GENES[0]], capture_output=True, text=True).stdout)
    pile = {}
    out = subprocess.run([f"{BIN}/samtools", "mpileup", "-aa", "-Q", "20", "-r", GENES[0], "-f", str(W / "ref.fa"), str(bam)],
                         capture_output=True, text=True).stdout
    for line in out.splitlines():
        f = line.split("\t"); pos = int(f[1]); bases = re.sub(r"\^.|\$", "", f[4])
        bases = re.sub(r"[+-](\d+)", lambda m: "", bases)
        pile[pos] = (bases.count(".") + bases.count(","), sum(bases.upper().count(x) for x in "ACGT"))
    for i in diff:
        tpos = utr5 + i + 1; ref_n, alt_n = pile.get(tpos, (0, 0))
        exn = next(k for k, j in enumerate(junc + [10**9], 1) if tpos <= j)
        rows.append((r, i + 1, (i // 3) + 1, exn, aln["macrocarpon"][i], aln["aethiopicum"][i], ref_n, alt_n))
    sam = subprocess.run([f"{BIN}/samtools", "view", str(bam), GENES[0]], capture_output=True, text=True).stdout
    for line in sam.splitlines():
        f = line.split("\t"); pos = int(f[3]); cig = re.findall(r"(\d+)([MIDNSHP=X])", f[5])
        if any(op == "S" for _, op in cig) and len(cig) > 1:
            pass
        start = pos; end = pos + sum(int(n) for n, op in cig if op in "MD=X") - 1
        clipped = any(op in "SH" for _, op in cig)
        for k, j in enumerate(junc, 1):
            if start <= j - 9 and end >= j + 10 and not clipped: jsum[(r, k)] += 1
with open(O / "rnaseq_check.tsv", "w") as fh:
    fh.write("run\tcds_nt\tcodon\texon\tmacrocarpon_base\taethiopicum_base\treads_genome_base\treads_other_base\n")
    for x in rows: fh.write("\t".join(map(str, x)) + "\n")
L = []
for r in RUNS:
    sub = [x for x in rows if x[0] == r]
    L.append(f"{r}: {totreads[r]} reads (MAPQ>=20) on GAME4; at the {len(sub)} mac-vs-aeth CDS differences, reads carry the "
             f"genome base {sum(x[6] for x in sub)} times and another base {sum(x[7] for x in sub)} times; sites with "
             f"<5 reads: {sum(1 for x in sub if x[6] + x[7] < 5)}; sites where another base exceeds 10% of reads: "
             f"{sum(1 for x in sub if x[6] + x[7] and x[7] / (x[6] + x[7]) > 0.1)}")
    L.append("  junction-spanning unclipped reads, exon k|k+1: " + ", ".join(f"{k}|{k+1}: {jsum[(r, k)]}" for k in range(1, len(junc) + 1)))
(O / "rnaseq_summary.txt").write_text("\n".join(L) + "\n"); print("\n".join(L))
