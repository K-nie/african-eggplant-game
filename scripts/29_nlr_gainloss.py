#!/usr/bin/env python
"""Tree-aware Dollo gain/loss of NLR orthogroups vs the genome-wide background.

Before calling torvum's excess of lineage-private NLRs an "expansion," we place
every NLR-containing orthogroup on the RQ0 species tree
(((aethiopicum,anguivi),macrocarpon),torvum), rooted on the long-branch outgroup
torvum, and count Dollo gains and losses per branch. Each orthogroup is born once
(gain at the LCA of the species that carry it) and can then only be lost, which
is the conservative reading for gene families. Unassigned singletons (each an
OrthoFinder-unclustered gene) count as one private gain on that species' terminal
branch.

The decision this feeds: a terminal-branch gain under Dollo is indistinguishable
from a true ortholog that diverged past OrthoFinder's similarity cutoff, so the
raw torvum gain count cannot by itself establish expansion. What IS informative is
whether NLR families are gained on the torvum branch at a HIGHER rate than the
genome-wide background is -- i.e. the tree-aware analogue of the within-species
Fisher enrichment. Both are reported; the genome-wide rate is the yardstick.
"""
from pathlib import Path
import csv, glob

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
OF = Path(sorted(glob.glob(str(ROOT / "data/orthofinder_out/Results_*")))[-1])
NLR = ROOT / "results/cluster_pull/nlr/out/nlr_genes.tsv"
TAB = ROOT / "results/tables"
SRC = ROOT / "results/source_data"

SPP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]

# rooted species tree, torvum outgroup: (((aeth,ang)n2,mac)n1,tor)root
TREE = ("root", [
    ("n1", [
        ("n2", [("aethiopicum", None), ("anguivi", None)]),
        ("macrocarpon", None)]),
    ("torvum", None)])
# branch order for reporting (branch == node subtended)
BRANCHES = ["aethiopicum", "anguivi", "n2", "macrocarpon", "n1", "torvum", "root"]


def leaves(node):
    name, ch = node
    if ch is None:
        return {name}
    out = set()
    for c in ch:
        out |= leaves(c)
    return out


def dollo(node, P):
    """Return (gain_branch, [loss_branches]) for present-set P under Dollo."""
    def contains(nd):
        return bool(leaves(nd) & P)

    def find_lca(nd):
        name, ch = nd
        if ch is None:
            return nd
        hit = [c for c in ch if contains(c)]
        return find_lca(hit[0]) if len(hit) == 1 else nd

    lca = find_lca(node)
    losses = []

    def collect(nd):
        name, ch = nd
        if ch is None:
            return
        for c in ch:
            if contains(c):
                collect(c)
            else:
                losses.append(c[0])          # maximal absent clade = one loss
    collect(lca)
    return lca[0], losses


# ---------- NLR-containing orthogroups + their full occupancy ----------
nlr_genes = {sp: set() for sp in SPP}
for r in csv.DictReader(open(NLR), delimiter="\t"):
    nlr_genes[r["species"]].add(r["gene"])
all_nlr = set().union(*nlr_genes.values())

og_present = {}                              # OG -> set(species) full occupancy
gene2og = {}
nlr_ogs = set()
with open(OF / "Orthogroups/Orthogroups.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        og = row["Orthogroup"]
        present = set()
        for sp in SPP:
            genes = [g.strip() for g in (row[sp] or "").split(",") if g.strip()]
            if genes:
                present.add(sp)
            for g in genes:
                gene2og[g] = og
                if g in all_nlr:
                    nlr_ogs.add(og)
        og_present[og] = present

# unassigned NLR genes -> private singleton families on their own terminal branch
unassigned_nlr = {sp: 0 for sp in SPP}
for sp in SPP:
    for g in nlr_genes[sp]:
        if g not in gene2og:
            unassigned_nlr[sp] += 1


def tally(og_sets, singletons):
    gains = {b: 0 for b in BRANCHES}
    losses = {b: 0 for b in BRANCHES}
    n_fam = 0
    for present in og_sets:
        g, ls = dollo(TREE, present)
        gains[g] += 1
        for b in ls:
            losses[b] += 1
        n_fam += 1
    for sp, k in singletons.items():        # each singleton = one terminal gain
        gains[sp] += k
        n_fam += k
    return gains, losses, n_fam


# ---------- NLR gain/loss ----------
nlr_gains, nlr_losses, nlr_nfam = tally(
    [og_present[o] for o in nlr_ogs], unassigned_nlr)

# ---------- genome-wide background gain/loss ----------
all_unassigned = {sp: 0 for sp in SPP}
with open(OF / "Orthogroups/Orthogroups_UnassignedGenes.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        for sp in SPP:
            if (row[sp] or "").strip():
                all_unassigned[sp] += 1
bg_gains, bg_losses, bg_nfam = tally(list(og_present.values()), all_unassigned)

# ---------- torvun-branch gain enrichment (tree-aware analogue of Fisher) ----------
tor_nlr_gain_frac = nlr_gains["torvum"] / nlr_nfam
tor_bg_gain_frac = bg_gains["torvum"] / bg_nfam
enrich = tor_nlr_gain_frac / tor_bg_gain_frac

# ---------- table ----------
TAB.mkdir(exist_ok=True); SRC.mkdir(exist_ok=True)
hdr = ["branch", "nlr_gains", "nlr_losses", "genome_gains", "genome_losses",
       "nlr_gain_frac", "genome_gain_frac"]
rows = []
for b in BRANCHES:
    rows.append([b, nlr_gains[b], nlr_losses[b], bg_gains[b], bg_losses[b],
                 f"{nlr_gains[b]/nlr_nfam:.4f}", f"{bg_gains[b]/bg_nfam:.4f}"])
for dest in (TAB / "Table9_NLR_gainloss.tsv", SRC / "Fig12_nlr_gainloss.csv"):
    delim = "," if dest.suffix == ".csv" else "\t"
    with open(dest, "w", newline="") as fh:
        w = csv.writer(fh, delimiter=delim)
        w.writerow(hdr); w.writerows(rows)

print(f"NLR families placed: {nlr_nfam}  (NLR OGs {len(nlr_ogs)} + unassigned "
      f"{sum(unassigned_nlr.values())})")
print(f"genome families placed: {bg_nfam}")
print(f"{'branch':12} {'NLRgain':>7} {'NLRloss':>7} {'BGgain':>8} {'BGloss':>7} "
      f"{'NLRg%':>7} {'BGg%':>7}")
for r in rows:
    print(f"{r[0]:12} {r[1]:7} {r[2]:7} {r[3]:8} {r[4]:7} "
          f"{float(r[5])*100:6.2f}% {float(r[6])*100:6.2f}%")
print(f"\ntorvum-branch NLR gain fraction   = {tor_nlr_gain_frac:.4f}")
print(f"torvum-branch genome gain fraction = {tor_bg_gain_frac:.4f}")
print(f"tree-aware torvum gain enrichment (NLR / background) = {enrich:.2f}x")
print("wrote Table9_NLR_gainloss.tsv + source_data/Fig12_nlr_gainloss.csv")
