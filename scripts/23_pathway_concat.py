#!/usr/bin/env python3
"""Concatenate per-family codon alignments into a pathway supermatrix.

Each family block is a pal2nal codon alignment (species-named headers) produced
on the cluster. Blocks differ in length and a family may be missing a species
(e.g. GAME18 has no torvum ortholog); that species is padded with gaps for the
full width of the block so every species spans the whole supermatrix. Emits the
supermatrix FASTA plus a partition table (family -> column range) for the record.
"""
import os, sys, glob

SPP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def main():
    base = sys.argv[1]  # dir holding <FAM>/<FAM>.codon.fasta
    blocks = sorted(glob.glob(f"{base}/*/*.codon.fasta"))
    cat = {sp: [] for sp in SPP}
    parts, pos = [], 0
    for b in blocks:
        fam = os.path.basename(b).split(".", 1)[0]
        seqs = read_fasta(b)
        if not seqs:
            print(f"[{fam}] EMPTY codon alignment — skipped"); continue
        L = len(next(iter(seqs.values())))
        if any(len(s) != L for s in seqs.values()):
            print(f"[{fam}] ragged block ({L}) — skipped"); continue
        for sp in SPP:
            cat[sp].append(seqs.get(sp, "-" * L))
        parts.append((fam, pos + 1, pos + L, sorted(seqs)))
        pos += L
        print(f"[{fam}] {L} cols, species {sorted(seqs)}")

    with open(f"{base}/pathway_supermatrix.fasta", "w") as fh:
        for sp in SPP:
            fh.write(f">{sp}\n{''.join(cat[sp])}\n")
    with open(f"{base}/pathway_partitions.tsv", "w") as fh:
        fh.write("family\tstart\tend\tspecies\n")
        for fam, a, b2, spp in parts:
            fh.write(f"{fam}\t{a}\t{b2}\t{','.join(spp)}\n")
    print(f"supermatrix: {len(SPP)} species x {pos} codon cols, {len(parts)} families")


if __name__ == "__main__":
    main()
