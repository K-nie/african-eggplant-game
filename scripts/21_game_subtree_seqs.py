#!/usr/bin/env python3
"""Build per-subtree codon-scan sequence inputs for a GAME family.

Reads the ortholog-clean subtree tip lists emitted by 20_game_subtrees.R, then
for each subtree subsets the family protein alignment to those tips, drops
columns that are all-gap in the subset (they carry no codon), and pulls the
matching unaligned CDS. pal2nal on the cluster back-translates each into a codon
alignment. Keeps the laptop light: sequence subsetting only.
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from importlib import import_module
prep = import_module("19_game_selection_prep")  # reuse read_fasta / cds_index / CDS

ROOT = prep.ROOT


def main():
    fam = sys.argv[1] if len(sys.argv) > 1 else "GAME4"
    base = f"{ROOT}/results/game_selection/{fam}"
    pep = dict(prep.read_fasta(f"{base}/{fam}.pep.aln.faa"))
    idx = {sp: prep.cds_index(p) for sp, p in prep.CDS.items()}

    subdirs = sorted(glob.glob(f"{base}/subtrees/{fam}_sub*"))
    if not subdirs:
        sys.exit(f"no subtrees under {base}/subtrees — run 20_game_subtrees.R first")

    for sd in subdirs:
        sid = os.path.basename(sd)
        tips = [t for t in open(f"{sd}/{sid}.tips.txt").read().splitlines() if t]
        aln = [(t, pep[t]) for t in tips]
        L = len(aln[0][1])
        # keep columns not all-gap across the subset
        keep = [c for c in range(L) if any(s[c] != "-" for _, s in aln)]
        pep_lines, cds_lines = [], []
        for name, seq in aln:
            sub = "".join(seq[c] for c in keep)
            pep_lines.append(f">{name}\n{sub}\n")
            sp, gid = name.split("__", 1)
            nt = idx[sp][gid]
            if len(nt) % 3 == 0 and nt[-3:].upper() in {"TAA", "TAG", "TGA"}:
                nt = nt[:-3]
            cds_lines.append(f">{name}\n{nt}\n")
        open(f"{sd}/{sid}.pep.aln.faa", "w").writelines(pep_lines)
        open(f"{sd}/{sid}.cds.fna", "w").writelines(cds_lines)
        print(f"[{sid}] {len(tips)} tips, {len(keep)} aln cols kept (of {L})")


if __name__ == "__main__":
    main()
