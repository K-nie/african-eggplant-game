#!/usr/bin/env python3
"""GAME8 25R/25S determinant: the 25R (SmGAME8, 510 aa) vs 25S (SlGAME8, 499 aa)
enzymes differ by a short loop insertion. Align all eggplant chr6 GAME8-region
copies with both references, locate the loop columns (where 25S carries a gap vs
25R), and score each eggplant copy for loop presence -> 25R-like vs 25S-like.
This resolves the ortholog(061027)-vs-paralog(061023) question for the orthoset."""
import subprocess, sys, os, tempfile
from Bio import SeqIO, AlignIO

BASE = "."
TREEFAA = f"{BASE}/results/phase1_anchor/GAME8_tree.faa"
MAFFT = "/opt/homebrew/bin/mafft"
OUT = sys.argv[1] if len(sys.argv) > 1 else "/tmp/game8_loop"

# tag map from the GFF audit (primary sollyc4.0 tag)
TAG = {
 "aeth__Solaet3_06g020000.1":"Solyc06g061027(GAME8)",
 "aeth__Solaet3_06g020010.1":"Solyc06g061023(paralog)",
 "ang__Solang8_06g020190.1":"Solyc06g061027(GAME8)",
 "ang__Solang8_06g020200.1":"Solyc06g061023(paralog)",
 "ang__Solang8_06g020210.1":"Solyc06g061027(GAME8)",
 "ang__Solang8_06g020220.1":"Solyc06g061023(paralog)",
 "mac__Solmac3_06g018390.1":"Solyc06g061027(GAME8)",
 "mac__Solmac3_06g018400.1":"Solyc06g061023(paralog)",
 "tor__Soltor1_06g019490.1":"Solyc06g061027(GAME8)",
 "tor__Soltor1_06g019240.3":"061023+061027(tor-cluster)",
 "tor__Soltor1_06g019390.2":"061023+061027(tor-cluster)",
 "tor__Soltor1_06g019410.1":"061023+061027(tor-cluster)",
 "REF_SmGAME8_25R":"REF-25R",
 "REF_SlGAME8_Solyc06g061027.1.1":"REF-25S",
}

recs = {r.id: r for r in SeqIO.parse(TREEFAA, "fasta")}
keep = [i for i in recs if i in TAG]  # drop GAME6 outgroup
with open(f"{OUT}.in.faa", "w") as fh:
    for i in keep:
        fh.write(f">{i}\n{str(recs[i].seq).replace('-','')}\n")

subprocess.run([MAFFT, "--localpair", "--maxiterate", "1000", f"{OUT}.in.faa"],
               stdout=open(f"{OUT}.aln.faa", "w"), stderr=subprocess.DEVNULL, check=True)
aln = AlignIO.read(f"{OUT}.aln.faa", "fasta")
seqs = {r.id: str(r.seq) for r in aln}
L = aln.get_alignment_length()

r25R = seqs["REF_SmGAME8_25R"]
r25S = seqs["REF_SlGAME8_Solyc06g061027.1.1"]
# loop columns = contiguous runs where 25R has residue but 25S has a gap, >=5 long
loop_cols = [c for c in range(L) if r25R[c] != "-" and r25S[c] == "-"]
# group into runs
runs = []
if loop_cols:
    s = p = loop_cols[0]
    for c in loop_cols[1:]:
        if c == p + 1:
            p = c
        else:
            runs.append((s, p)); s = p = c
    runs.append((s, p))
runs = [r for r in runs if r[1]-r[0]+1 >= 5]  # keep substantial indels (the loop)
print(f"# alignment length {L}; 25R-specific insertion runs (>=5 col, present in 25R, gap in 25S):")
for (a,b) in runs:
    print(f"#   cols {a}-{b} (len {b-a+1}): 25R='{r25R[a:b+1]}'")
if not runs:
    print("# NO >=5-col 25R-specific insertion found; reporting all single-gap cols count instead")

def loop_occupancy(seq):
    tot = cov = 0
    for (a,b) in runs:
        for c in range(a,b+1):
            tot += 1
            if seq[c] != "-":
                cov += 1
    return cov, tot

print("\nid\ttag\tlen\tloop_residues_present/total\tcall")
for i in keep:
    cov, tot = loop_occupancy(seqs[i])
    L_i = len(str(recs[i].seq).replace('-',''))
    if tot == 0:
        call = "NA"
    else:
        frac = cov/tot
        call = "25R-like(has loop)" if frac >= 0.6 else ("25S-like(no loop)" if frac <= 0.2 else "partial")
    print(f"{i}\t{TAG[i]}\t{L_i}\t{cov}/{tot}\t{call}")
