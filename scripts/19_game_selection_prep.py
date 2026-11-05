#!/usr/bin/env python3
"""Prep codon-selection-scan inputs for one GAME family.

Takes the per-family protein alignment + gene tree already built on the cluster,
pulls the matching CDS for the four focal Solanum genomes, and stages:
  <FAM>.pep.aln.faa   ingroup protein alignment (tomato REF dropped)
  <FAM>.cds.fna       unaligned ingroup CDS, headers == alignment tip names
  <FAM>.tips.tsv      tip -> species, RELAX role (test = aeth+mac domesticated,
                       ref = anguivi+torvum wild)
  <FAM>.ingroup.nwk   family gene tree with the tomato REF_ tip pruned
The codon alignment (pal2nal) and the HyPhy runs happen on the cluster; this
script only builds the inputs so the laptop stays light. The ingroup tree feeds
20_game_subtrees.R, which carves the ortholog-clean subclades for the scan.

Tomato is dropped for now (no local tomato CDS); the scan is ingroup-only.
"""
import argparse, glob, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CDS = {
    "aethiopicum": f"{ROOT}/data/genomes/aethiopicum/Saethiopicum_cds.fasta",
    "anguivi":     f"{ROOT}/data/genomes/anguivi/Sanguivi_cds.fasta",
    "macrocarpon": f"{ROOT}/data/genomes/macrocarpon/Smacrocarpon_cds.fasta",
    "torvum":      f"{ROOT}/data/genomes/torvum/Storvum_cds.fasta",
}
TEST_SPP = {"aethiopicum", "macrocarpon"}   # domesticated tips -> RELAX test set
#   CORRECTED 2026-10-09: the domestication contrast is the two independent
#   domesticates (S. aethiopicum, S. macrocarpon) vs their wild relatives
#   (S. anguivi, S. torvum). The former {aeth, ang} test set was backwards:
#   anguivi is the wild progenitor and macrocarpon an independent domesticate.


def read_fasta(path):
    name, seq, out = None, [], []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(seq)))
                name, seq = line[1:], []
            else:
                seq.append(line)
    if name is not None:
        out.append((name, "".join(seq)))
    return out


def cds_index(path):
    """Map mRNA id (e.g. Solaet3_06g020090.1) -> sequence."""
    idx = {}
    for hdr, seq in read_fasta(path):
        m = re.match(r"mRNA:(\S+)", hdr)
        if m:
            idx[m.group(1)] = seq
    return idx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--family", default="GAME4")
    ap.add_argument("--aln", help="protein alignment; default from family dir")
    ap.add_argument("--tree", help="gene tree; default the family .treefile")
    ap.add_argument("--outdir", help="default results/game_selection/<FAM>")
    args = ap.parse_args()
    fam = args.family
    famdir = f"{ROOT}/results/cluster_pull/game/family/{fam}"
    aln = args.aln or f"{famdir}/{fam}.aln.faa"
    outdir = args.outdir or f"{ROOT}/results/game_selection/{fam}"
    os.makedirs(outdir, exist_ok=True)

    aln_recs = read_fasta(aln)
    ingroup = [(n, s) for n, s in aln_recs if "__" in n]  # drop REF_* (tomato)
    dropped = [n for n, _ in aln_recs if "__" not in n]

    # load only the CDS files we need
    idx = {sp: cds_index(p) for sp, p in CDS.items()}

    pep_lines, cds_lines, tip_rows, missing = [], [], [], []
    for name, aseq in ingroup:
        sp, gid = name.split("__", 1)
        seq = idx.get(sp, {}).get(gid)
        if seq is None:
            missing.append(name)
            continue
        pep_lines.append(f">{name}\n{aseq}\n")
        # strip a trailing stop codon so pal2nal's length check passes
        if len(seq) % 3 == 0 and seq[-3:].upper() in {"TAA", "TAG", "TGA"}:
            seq = seq[:-3]
        cds_lines.append(f">{name}\n{seq}\n")
        role = "test" if sp in TEST_SPP else "reference"
        tip_rows.append(f"{name}\t{sp}\t{role}\n")

    if missing:
        sys.exit(f"ERROR: no CDS for {len(missing)} tips: {missing[:5]} ...")

    with open(f"{outdir}/{fam}.pep.aln.faa", "w") as fh:
        fh.writelines(pep_lines)
    with open(f"{outdir}/{fam}.cds.fna", "w") as fh:
        fh.writelines(cds_lines)
    with open(f"{outdir}/{fam}.tips.tsv", "w") as fh:
        fh.write("tip\tspecies\trole\n")
        fh.writelines(tip_rows)

    # prune the tomato REF_ tip(s) from the gene tree -> ingroup tree for 20_game_subtrees.R
    tree = args.tree or next(iter(glob.glob(f"{famdir}/**/*.treefile", recursive=True)
                                  + glob.glob(f"{famdir}/*.treefile")), None)
    if tree:
        from Bio import Phylo
        t = Phylo.read(tree, "newick")
        for tip in [x for x in t.get_terminals() if x.name and x.name.startswith("REF_")]:
            t.prune(tip)
        Phylo.write(t, f"{outdir}/{fam}.ingroup.nwk", "newick")
    else:
        print(f"[{fam}] WARNING: no treefile found -> ingroup.nwk not written")

    n_test = sum(1 for r in tip_rows if "\ttest\n" in r)
    print(f"[{fam}] ingroup tips: {len(tip_rows)}  (test/aeth+mac: {n_test}, "
          f"reference/anguivi+torvum: {len(tip_rows)-n_test})")
    print(f"[{fam}] dropped (no local CDS): {dropped}")
    print(f"[{fam}] wrote pep.aln.faa, cds.fna, tips.tsv, ingroup.nwk -> {outdir}")


if __name__ == "__main__":
    main()
