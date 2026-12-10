#!/usr/bin/env python3
"""GAME4 paralog residue comparison -- steps 2 & 3.

Step 2  CDS integrity + conserved P450 motif check  -> motif_check.tsv
Step 3  pairwise amino-acid identity from the MAFFT L-INS-i alignment -> identity_matrix.tsv

Integrity: for each eggplant copy translate the annotated CDS (standard table), count
internal (premature) stop codons, test CDS length modulo 3 (frameshift indicator), and
compare protein length to tomato GAME4 (487 aa, NP_001352903.1).

Motifs (located in tomato GAME4, then read off the alignment columns in every copy):
  heme-binding  FxxGxRxCxG  (PROSITE PS00086 [FW]-x-x-[GD]-x-[RKHPT]-x-C-[LIVMFAP]-[GAD])
  K-helix       ExxR
  I-helix       (A/G)GxxT
A motif is "intact" in a copy if the residues read at the GAME4 motif columns still match
the motif regex.
"""
import os, re, sys, itertools
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from Bio.Seq import Seq

OUT = "results/game4_paralogs"
TOM_LEN = 487  # tomato GAME4 reference protein length

def read_fasta(path):
    d, name, seq = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name: d[name] = "".join(seq)
            name = line[1:].split()[0]; seq = []
        else:
            seq.append(line.strip())
    if name: d[name] = "".join(seq)
    return d

# ---- gather CDS for the six eggplant copies + tomato GAME4 ----
CDS_SOURCES = {
    "Saet_chr10_Solaet3_10g021600": ("data/genomes/aethiopicum/Saethiopicum_cds.fasta", "Solaet3_10g021600.1"),
    "Saet_chr8_Solaet3_08g005700":  ("data/genomes/aethiopicum/Saethiopicum_cds.fasta", "Solaet3_08g005700.1"),
    "Sang_chr10_Solang8_10g021550": ("data/genomes/anguivi/Sanguivi_cds.fasta", "Solang8_10g021550.1"),
    "Sang_chr8_Solang8_08g006260":  ("data/genomes/anguivi/Sanguivi_cds.fasta", "Solang8_08g006260.1"),
    "Smac_chr10_Solmac3_10g020950": ("data/genomes/macrocarpon/Smacrocarpon_cds.fasta", "Solmac3_10g020950.1"),
    "Smac_chr8_Solmac3_08g005930":  ("data/genomes/macrocarpon/Smacrocarpon_cds.fasta", "Solmac3_08g005930.1"),
    "SlGAME4_Solyc12g006460":       ("results/game4_identity/refs/tomato_GAME4.cds.fna", "NP_001352903.1"),
}
cds_cache = {}
def get_cds(path, gid):
    if path not in cds_cache:
        cds_cache[path] = read_fasta(path)
    d = cds_cache[path]
    for k, v in d.items():
        if gid in k:
            return v
    raise KeyError(f"{gid} not in {path}")

# ---- STEP 2a: integrity ----
integ = {}
for label, (path, gid) in CDS_SOURCES.items():
    nt = get_cds(path, gid).upper().replace("U", "T")
    mod3 = len(nt) % 3
    trimmed = nt[: len(nt) - mod3]
    aa = str(Seq(trimmed).translate(table=1))
    terminal_stop = aa.endswith("*")
    core = aa[:-1] if terminal_stop else aa
    internal_stops = core.count("*")
    prot_len = len(core.replace("*", ""))
    integ[label] = dict(cds_nt=len(nt), mod3=mod3, prot_len=prot_len,
                        internal_stops=internal_stops, terminal_stop=terminal_stop,
                        len_vs_tomato=prot_len - TOM_LEN)

# ---- STEP 3: alignment + identity ----
aln = read_fasta(f"{OUT}/game4_set.aln.faa")
L = len(next(iter(aln.values())))
assert all(len(s) == L for s in aln.values()), "ragged alignment"
labels = list(aln.keys())

def pid(a, b):
    """% identity over columns where BOTH have a residue (no gap in either)."""
    n = same = 0
    for x, y in zip(aln[a], aln[b]):
        if x != "-" and y != "-":
            n += 1
            if x == y: same += 1
    return 100.0 * same / n if n else 0.0

with open(f"{OUT}/identity_matrix.tsv", "w") as f:
    f.write("label\t" + "\t".join(labels) + "\n")
    for a in labels:
        f.write(a + "\t" + "\t".join(f"{pid(a,b):.1f}" for b in labels) + "\n")

# ---- STEP 2b: motifs, located on tomato GAME4 then mapped through the alignment ----
REF = "SlGAME4_Solyc12g006460"
ref_aln = aln[REF]
# ungapped ref sequence + map: ungapped index -> alignment column
ref_seq = ref_aln.replace("-", "")
col_of = []  # col_of[i] = alignment column of ungapped ref residue i
for col, ch in enumerate(ref_aln):
    if ch != "-":
        col_of.append(col)

heme_cys_window = 10
# heme: PROSITE PS00086
heme_re = re.compile(r"[FW].[AGSTPV]G.[RKHPT].C[LIVMFAP][GAD]")
# fallback classic
heme_re2 = re.compile(r"F..G.R.C.G")
def find_heme(seq):
    m = list(heme_re.finditer(seq)) or list(heme_re2.finditer(seq))
    return m
hm = find_heme(ref_seq)
exxr = [m for m in re.finditer(r"E..R", ref_seq)]
ihelix = [m for m in re.finditer(r"[AG]G..T", ref_seq)]

print("=== tomato GAME4 motif diagnostics ===")
print("protein length:", len(ref_seq))
print("heme candidates:", [(m.start(), m.group()) for m in hm])
heme_start = hm[-1].start(); heme_motif = ref_seq[heme_start:heme_start+10]
heme_cys_idx = heme_start + heme_motif.index("C")
print(f"  chosen heme motif @ {heme_start}: {heme_motif}  (Cys at residue {heme_cys_idx})")
print("ExxR candidates (pos,seq):", [(m.start(), m.group()) for m in exxr])
# K-helix ExxR: canonical spacing ~ 70-130 residues upstream of heme Cys
kh = [m for m in exxr if heme_cys_idx-140 <= m.start() <= heme_cys_idx-50]
print("  K-helix ExxR (spacing-filtered):", [(m.start(), m.group()) for m in kh])
print("I-helix (A/G)GxxT candidates:", [(m.start(), m.group()) for m in ihelix])
ih = [m for m in ihelix if heme_cys_idx-230 <= m.start() <= heme_cys_idx-110]
print("  I-helix (spacing-filtered):", [(m.start(), m.group()) for m in ih])
