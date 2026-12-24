#!/usr/bin/env python3
"""Fig 7c fit input: the torvum-matched supermatrix (GAME1, GAME11, GAME2, GAME6 blocks in scripts/23 order) with the
GAME2 block replaced by the S. torvum chromosome-7 alignment (results/game2_torvum_chr7/GAME2_chr7.codon.fasta).
The committed matrix is checked block by block against the per-family codon alignments before the swap."""
P = "results/game_selection/_pathway"; G = f"{P}_GAMEonly"; O = "results/game2_torvum_chr7"
def rf(p):
    d = {}; n = None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = ""
        elif n: d[n] += l
    return d
sm = rf("results/game17_18_removal/inputs_before/_pathway_GAMEonly/torvum_matched_supermatrix.fasta"); pos = 0; blocks = {}
for fam in ("GAME1", "GAME11", "GAME2", "GAME6"):
    b = rf(f"{P}/{fam}/{fam}.chr10.codon.fasta" if fam == "GAME2" else f"{P}/{fam}/{fam}.codon.fasta"); L = len(next(iter(b.values())))
    assert all(sm[s][pos:pos + L] == b[s] for s in sm), fam
    blocks[fam] = b; pos += L
assert pos == len(sm["aethiopicum"])
blocks["GAME2"] = rf(f"{O}/GAME2_chr7.codon.fasta")
with open(f"{O}/torvum_matched_GAME2chr7_supermatrix.fasta", "w") as fh:
    for s in ("aethiopicum", "anguivi", "macrocarpon", "torvum"):
        fh.write(f">{s}\n{''.join(blocks[f][s] for f in ('GAME1', 'GAME11', 'GAME2', 'GAME6'))}\n")
print("blocks verified; new matrix", sum(len(blocks[f]['aethiopicum']) for f in blocks) // 3, "codons")
