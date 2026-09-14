#!/usr/bin/env python
"""Cut the NLR NB-ARC gene tree into subfamily clades for the RQ5 codon-level
selection scan.

RQ5 asks whether diversifying selection concentrates on the LRR recognition
surface. MEME/FUBAR need a per-clade codon alignment of homologous, alignable
sequences -- run the whole 1,460-tip NLR set as one alignment and the LRR is
unalignable across distant subfamilies. So partition the existing NB-ARC gene
tree (results/cluster_pull/nlr/tree/nlr_nbarc.treefile, tips = species__gene)
into subfamily clades of tractable size.

Method: midpoint-root the gene tree, then a size-bounded greedy decomposition --
repeatedly split any subtree with more than MAX_CLADE leaves into its children;
the resulting frontier partitions every tip into a subtree of <= MAX_CLADE
leaves. Emit each frontier subtree with >= MIN_CLADE leaves as a clade. Subtrees
below the floor are lineage-specific singletons/pairs not amenable to a clade
alignment and are set aside (counted, not analysed). Per clade we record tip
count, per-species composition, and the maximum within-clade patristic distance
as an alignability QC flag.

All four species are kept in each clade (macrocarpon included as a divergence
outgroup where present) -- more sequences give MEME/FUBAR more site-level power,
and we have local macrocarpon CDS (unlike the GAME scan, which was ingroup-only
for lack of a local tomato CDS).

Output: config/nlr_clades.tsv (one row per clade). Downstream: script 35 pulls
full-length protein+CDS per clade; cluster/nlr_selection.sh runs MEME/FUBAR.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path
from collections import Counter
import dendropy

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
TREE = ROOT / "results/cluster_pull/nlr/tree/nlr_nbarc.treefile"
META = ROOT / "results/cluster_pull/nlr/tree/nlr_tip_meta.tsv"
OUT = ROOT / "config/nlr_clades.tsv"
SPECIES = ("aethiopicum", "anguivi", "torvum", "macrocarpon")


def load_meta(path):
    """tip_label -> (species, gene, class). The file has no header."""
    m = {}
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 4:
                m[f[0]] = (f[1], f[2], f[3])
    return m


def size_bounded_partition(tree, max_c):
    """Greedy: split any subtree with > max_c leaves into its children. Returns a
    list of internal/leaf nodes that partition every tip, each with <= max_c
    leaves (or an unsplittable leaf)."""
    result, stack = [], [tree.seed_node]
    while stack:
        node = stack.pop()
        n = len(node.leaf_nodes())
        if n > max_c and node.child_nodes():
            stack.extend(node.child_nodes())
        else:
            result.append(node)
    return result


def main():
    ap = argparse.ArgumentParser(description="Cut NB-ARC tree into NLR clades")
    ap.add_argument("--min-clade", type=int, default=6,
                    help="min tips to emit a clade (HyPhy floor; default 6)")
    ap.add_argument("--max-clade", type=int, default=60,
                    help="max tips before a subtree is split (default 60)")
    a = ap.parse_args()

    meta = load_meta(META)
    tree = dendropy.Tree.get(path=str(TREE), schema="newick",
                             preserve_underscores=True)
    ntips = len(tree.leaf_nodes())
    tree.reroot_at_midpoint(update_bipartitions=False)
    pdm = tree.phylogenetic_distance_matrix()

    parts = size_bounded_partition(tree, a.max_clade)
    clades, dropped_tips = [], 0
    for node in parts:
        leaves = node.leaf_nodes()
        labels = [lf.taxon.label for lf in leaves]
        if len(labels) < a.min_clade:
            dropped_tips += len(labels)
            continue
        clades.append(labels)

    # deterministic order: largest clades first, then by first label
    clades.sort(key=lambda ls: (-len(ls), sorted(ls)[0]))

    rows = []
    for i, labels in enumerate(clades, 1):
        cid = f"NLRclade_{i:03d}"
        sp = Counter(meta.get(l, ("?", "?", "?"))[0] for l in labels)
        taxa = [lf.taxon for lf in tree.leaf_nodes() if lf.taxon.label in set(labels)]
        maxd = 0.0
        for j in range(len(taxa)):
            for k in range(j + 1, len(taxa)):
                d = pdm.patristic_distance(taxa[j], taxa[k])
                if d > maxd:
                    maxd = d
        rows.append(dict(
            clade=cid, n_tips=len(labels),
            n_aethiopicum=sp["aethiopicum"], n_anguivi=sp["anguivi"],
            n_torvum=sp["torvum"], n_macrocarpon=sp["macrocarpon"],
            n_species=sum(1 for s in SPECIES if sp[s] > 0),
            max_patristic=round(maxd, 5),
            members=",".join(sorted(labels))))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    cols = ["clade", "n_tips", "n_aethiopicum", "n_anguivi", "n_torvum",
            "n_macrocarpon", "n_species", "max_patristic", "members"]
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    kept = sum(r["n_tips"] for r in rows)
    print(f"tips={ntips}  clades={len(rows)}  tips_in_clades={kept}  "
          f"tips_dropped(<{a.min_clade})={dropped_tips}")
    print(f"clade size: min={min(r['n_tips'] for r in rows)} "
          f"max={max(r['n_tips'] for r in rows)} "
          f"median={sorted(r['n_tips'] for r in rows)[len(rows)//2]}")
    multi = sum(1 for r in rows if r["n_species"] >= 2)
    aeth = sum(1 for r in rows if r["n_aethiopicum"] >= 1)
    print(f"clades with >=2 species: {multi}/{len(rows)}  "
          f"clades with an aethiopicum member (AlphaFold rep): {aeth}/{len(rows)}")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
