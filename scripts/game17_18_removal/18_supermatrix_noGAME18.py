#!/usr/bin/env python3
"""GAME-only supermatrices without GAME18. Source: the GAME7-corrected supermatrices in _pathway_GAMEonly
(GAMEonly_supermatrix.fasta = .game7corr.fasta, md5 checked; block order of scripts/23: GAME1, GAME11, GAME18, GAME2,
GAME4, GAME6, GAME7). The GAME18 block (codon columns 2698-4164 of the 7-family matrix, verified equal to
_pathway/GAME18/GAME18.codon.fasta) is cut out. GAMEnoGAME4 additionally lacks GAME4, as in the original."""
import hashlib
P = "results/game_selection/_pathway"; O = "results/game17_18_removal/supermatrix"
def rf(p):
    d = {}; n = None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = ""
        else: d[n] += l
    return d
assert hashlib.md5(open(f"{P}_GAMEonly/GAMEonly_supermatrix.fasta", "rb").read()).hexdigest() == \
       hashlib.md5(open(f"{P}_GAMEonly/GAMEonly_supermatrix.game7corr.fasta", "rb").read()).hexdigest()
ORDER = ["GAME1", "GAME11", "GAME18", "GAME2", "GAME4", "GAME6", "GAME7"]
sm = rf(f"{P}_GAMEonly/GAMEonly_supermatrix.fasta"); blocks = {}; pos = 0
for fam in ORDER:
    L = len(next(iter(rf(f"{P}/{fam}/{fam}.codon.fasta").values())))
    blocks[fam] = (pos, pos + L); pos += L
assert pos == len(sm["aethiopicum"])
g18 = rf(f"{P}/GAME18/GAME18.codon.fasta"); a, b = blocks["GAME18"]
assert all(sm[s][a:b] == g18.get(s, "-" * (b - a)) for s in sm)
for tag, drop in (("GAMEonly_noGAME18", {"GAME18"}), ("GAMEnoGAME4_noGAME18", {"GAME18", "GAME4"})):
    keep = [f for f in ORDER if f not in drop]
    with open(f"{O}/{tag}_supermatrix.fasta", "w") as fh:
        for s in ("aethiopicum", "anguivi", "macrocarpon", "torvum"):
            fh.write(f">{s}\n{''.join(sm[s][blocks[f][0]:blocks[f][1]] for f in keep)}\n")
    with open(f"{O}/{tag}_partitions.tsv", "w") as fh:
        fh.write("family\tstart\tend\n"); p = 1
        for f in keep:
            L = blocks[f][1] - blocks[f][0]; fh.write(f"{f}\t{p}\t{p + L - 1}\n"); p += L
    print(tag, keep, (p - 1) // 3, "codons")
# with-GAME18 control on the same (corrected) matrix
import shutil; shutil.copy(f"{P}_GAMEonly/GAMEonly_supermatrix.fasta", f"{O}/GAMEonly_withGAME18_supermatrix.fasta")
