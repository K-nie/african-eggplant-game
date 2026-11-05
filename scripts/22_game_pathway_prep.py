#!/usr/bin/env python3
"""Build inputs for the pathway-level concatenated RELAX test across GAME families.

For each family we must pick ONE single-copy ortholog set (one copy per species),
not a paralog mixture. We anchor on the tomato reference gene: the true ortholog
of the characterised tomato GAME gene is the largest clade around that tomato tip
in which no focal species appears more than once. We take one member per species
from that clade, drop tomato (no local tomato CDS), subset+degap the family
protein alignment, and pull the matching CDS -- headers renamed to the bare
species name so pal2nal pairing and cross-family concatenation are trivial.

Outputs, per family, under results/game_selection/_pathway/<FAM>/:
  <FAM>.pep.aln.faa   ortholog protein alignment (species-named)
  <FAM>.cds.fna       ortholog CDS (species-named)
Plus a manifest and the 4-taxon RQ0 species trees (plain + RELAX-tagged).
The cluster job pal2nal's each block, concatenates by species, then runs
RELAX + BUSTED on the supermatrix.
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from importlib import import_module
prep = import_module("19_game_selection_prep")
from Bio import Phylo

ROOT = prep.ROOT
CDS = prep.CDS
SPP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
TEST_SPP = {"aethiopicum", "macrocarpon"}   # CORRECTED 2026-10-09: domesticated tips
FAMILIES = ["GAME1","GAME2","GAME4","GAME6","GAME7","GAME11","GAME18","SGT1","SGT2","SGT3"]
# Families to run without S. torvum because its only OG copy is a non-orthologous
# paralog, not the true ortholog. GAME4 CORRECTED 2026-11-02: the true GAME4 is the
# chr10 clade (aeth Solaet3_10g021600, ang Solang8_10g021550, mac Solmac3_10g020950,
# syntenic to tomato chr12). S. torvum lacks a chr10 copy -- its only OG0000319 member
# Soltor1_08g005850 is the chr8 transposed paralog (tblastn best hit tomato chr8 90.5%,
# vs 34.6% to the chr10 GAME4), so including it mixes a paralog into the ortholog set.
# Dropping torvum makes GAME4 a 3-taxon family exactly like GAME18 (which has no torvum
# copy at all). See docs/analyses/26_game4_identity.md.
DROP_TORVUM = {"GAME4"}
RQ0 = f"{ROOT}/results/source_data/Fig3_rq0_supermatrix.nwk"


def species_of(tip):
    return tip.split("__", 1)[0] if "__" in tip else None  # None for REF_ (tomato)


def ortholog_clade_tips(treefile):
    """One ortholog per species: the copy closest to the tomato reference gene.

    Anchoring on the characterised tomato GAME gene, each focal species' true
    co-ortholog is its tip with the smallest patristic distance to tomato. This
    always resolves (unlike a strict monophyly walk, which fails when the tomato
    neighbourhood already contains a within-species paralog duplication) and
    picks the reference-orthologous copy rather than an arbitrary paralog.
    """
    tree = Phylo.read(treefile, "newick")
    tom = next((t for t in tree.get_terminals() if t.name and t.name.startswith("REF_")), None)
    if tom is None:
        return None
    best = {}   # species -> (tip_name, distance)
    for t in tree.get_terminals():
        if not t.name or t.name.startswith("REF_"):
            continue
        sp = species_of(t.name)
        d = tree.distance(tom, t)
        if sp not in best or d < best[sp][1]:
            best[sp] = (t.name, d)
    return [v[0] for v in best.values()]


def read_aln(path):
    return prep.read_fasta(path)


def main():
    outbase = f"{ROOT}/results/game_selection/_pathway"
    os.makedirs(outbase, exist_ok=True)
    idx = {sp: prep.cds_index(p) for sp, p in CDS.items()}
    manifest = ["family\tn_species\tspecies\ttips"]
    for fam in FAMILIES:
        fdir = f"{ROOT}/results/cluster_pull/game/family/{fam}"
        tf = glob.glob(f"{fdir}/**/*.treefile", recursive=True)
        aln = f"{fdir}/{fam}.aln.faa"
        if not tf or not os.path.exists(aln):
            print(f"[{fam}] SKIP (no tree/aln)"); continue
        tips = ortholog_clade_tips(tf[0])
        if not tips:
            print(f"[{fam}] SKIP (no tomato-anchored ortholog clade)"); continue
        pep = dict(read_aln(aln))
        # one tip per species (already single-copy); keep in SPP order
        by_sp = {species_of(t): t for t in tips}
        spp = [s for s in SPP if not (fam in DROP_TORVUM and s == "torvum")]
        use = [(sp, by_sp[sp]) for sp in spp if sp in by_sp]
        # subset + degap the protein alignment across the chosen tips
        seqs = [pep[t] for _, t in use]
        L = len(seqs[0])
        keep = [c for c in range(L) if any(s[c] != "-" for s in seqs)]
        od = f"{outbase}/{fam}"; os.makedirs(od, exist_ok=True)
        with open(f"{od}/{fam}.pep.aln.faa", "w") as fp, open(f"{od}/{fam}.cds.fna", "w") as fc:
            for sp, t in use:
                fp.write(f">{sp}\n" + "".join(pep[t][c] for c in keep) + "\n")
                nt = idx[sp][t.split("__", 1)[1]]
                if len(nt) % 3 == 0 and nt[-3:].upper() in {"TAA","TAG","TGA"}:
                    nt = nt[:-3]
                fc.write(f">{sp}\n{nt}\n")
        got = [sp for sp, _ in use]
        manifest.append(f"{fam}\t{len(got)}\t{','.join(got)}\t{','.join(t for _,t in use)}")
        print(f"[{fam}] ortholog set: {len(got)} species {got}  ({len(keep)} aa cols)")

    with open(f"{outbase}/pathway_manifest.tsv", "w") as fh:
        fh.write("\n".join(manifest) + "\n")

    # 4-taxon RQ0 species trees (strip support labels)
    import re
    nwk = open(RQ0).read().strip()
    nwk = re.sub(r"\)\d[^,:()]*:", "):", nwk)       # drop internal support labels
    nwk = re.sub(r":[0-9.eE+-]+", "", nwk)          # drop branch lengths
    open(f"{outbase}/species.nwk", "w").write(nwk + "\n")
    relax = nwk
    for sp in TEST_SPP:
        relax = relax.replace(sp, sp + "{Test}")
    open(f"{outbase}/species.relax.nwk", "w").write(relax + "\n")
    print(f"[species tree] {nwk}")
    print(f"[relax tree]   {relax}")
    print(f"wrote inputs + manifest under {outbase}")


if __name__ == "__main__":
    main()
