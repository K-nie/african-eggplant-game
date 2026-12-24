#!/usr/bin/env python3
"""GAME-only supermatrices without GAME18 AND with the GAME2 block on the syntenic S. torvum chr7 copy
(results/game2_torvum_chr7/GAME2_chr7.codon.fasta). Starts from the no-GAME18 matrices of script 18 (block order
GAME1, GAME11, GAME2, GAME4, GAME6, GAME7; partitions written there) and swaps the GAME2 block."""
O = "results/game17_18_removal/supermatrix"
def rf(p):
    d = {}; n = None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = ""
        elif n: d[n] += l
    return d
# committed chr10 block (renamed to GAME2.chr10.codon.fasta on 2026-12-23)
g2old = rf("results/game_selection/_pathway/GAME2/GAME2.chr10.codon.fasta"); g2new = rf("results/game2_torvum_chr7/GAME2_chr7.codon.fasta")
for tag in ("GAMEonly_noGAME18", "GAMEnoGAME4_noGAME18"):
    sm = rf(f"{O}/{tag}_supermatrix.fasta")
    parts = [l.split("\t") for l in open(f"{O}/{tag}_partitions.tsv").read().splitlines()[1:]]
    out = {s: "" for s in sm}; newparts = []; p = 1
    for fam, a, b in parts:
        a, b = int(a), int(b); blk = {s: sm[s][a - 1:b] for s in sm}
        if fam == "GAME2":
            assert blk == {s: g2old[s] for s in sm}; blk = g2new
        for s in sm: out[s] += blk[s]
        L = len(blk["aethiopicum"]); newparts.append((fam, p, p + L - 1)); p += L
    t2 = tag + "_GAME2chr7"
    with open(f"{O}/{t2}_supermatrix.fasta", "w") as fh:
        for s in ("aethiopicum", "anguivi", "macrocarpon", "torvum"): fh.write(f">{s}\n{out[s]}\n")
    with open(f"{O}/{t2}_partitions.tsv", "w") as fh:
        fh.write("family\tstart\tend\n"); [fh.write(f"{f}\t{a}\t{b}\n") for f, a, b in newparts]
    print(t2, (p - 1) // 3, "codons")
