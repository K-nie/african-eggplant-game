#!/usr/bin/env python
"""GAME/SGT per-gene tree congruence: for every gene built under both ML engines
(IQ-TREE ModelFinder+UFBoot and RAxML-NG LG+G4), produce the three requested
comparisons plus a congruence summary table.

  (1) tanglegram RAxML-NG vs IQ-TREE  + cophenetic (patristic) correlation
  (2) tanglegram gene tree vs the RQ0 species tree ((aeth,ang),mac,tor)
  (3) cophenetic distance matrices (RAxML, IQ-TREE) + their scatter/correlation

Robinson-Foulds distance between the two engines is computed from unrooted
bipartitions. No dendropy/ete3 on the local env, so distances use Bio.Phylo and
RF is computed directly from clade bipartitions.
"""
from pathlib import Path
import re
import csv
import numpy as np
from scipy.stats import pearsonr, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo
from io import StringIO

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
FAM = ROOT / "results" / "cluster_pull" / "game" / "family"
OUT = ROOT / "results" / "game_cophylo"
FIG = ROOT / "results" / "figures"
TAB = ROOT / "results" / "tables"
for d in (OUT, FIG, TAB):
    d.mkdir(parents=True, exist_ok=True)

GENES = ["GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11",
         "GAME18", "SGT1", "SGT2", "SGT3"]

SP_COL = {"aethiopicum": "#0072B2", "anguivi": "#009E73",
          "macrocarpon": "#E69F00", "torvum": "#CC79A7", "REF": "#000000"}
SP_ORDER = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]

# RQ0 species tree (rooted on torvum): ((aeth,ang),mac,tor)
SPECIES_NWK = "((aethiopicum:0.0022,anguivi:0.0017):0.0105,macrocarpon:0.0129,torvum:0.0542);"


def sp_of(name):
    if name.startswith("REF"):
        return "REF"
    return name.split("__")[0]


def read_tree(path):
    return Phylo.read(str(path), "newick")


def cophenetic(tree, tips):
    """patristic tip-to-tip distance matrix in the given tip order."""
    n = len(tips)
    M = np.zeros((n, n))
    term = {t.name: t for t in tree.get_terminals()}
    for i in range(n):
        for j in range(i + 1, n):
            d = tree.distance(term[tips[i]], term[tips[j]])
            M[i, j] = M[j, i] = d
    return M


def bipartitions(tree, allset):
    """unrooted non-trivial bipartitions as canonical frozensets."""
    parts = set()
    for cl in tree.get_nonterminals():
        side = frozenset(t.name for t in cl.get_terminals())
        comp = allset - side
        if 1 < len(side) < len(allset) - 1:
            parts.add(min(side, comp, key=lambda s: (len(s), sorted(s))))
    return parts


def rf_distance(t1, t2, allset):
    b1, b2 = bipartitions(t1, allset), bipartitions(t2, allset)
    return len(b1 ^ b2), len(b1), len(b2)


def mean_support(nwk_text, iqtree=False):
    """mean internal support; IQ-TREE labels are SHaLRT/UFBoot -> take UFBoot."""
    if iqtree:
        vals = [float(b) for _, b in re.findall(r"\)([\d.]+)/([\d.]+):", nwk_text)]
    else:
        vals = [float(v) for v in re.findall(r"\)(\d+):", nwk_text)]
    return float(np.mean(vals)) if vals else float("nan")


def best_model(gene):
    f = FAM / gene / "iqtree" / f"{gene}.iqtree"
    if f.exists():
        m = re.search(r"Best-fit model according to BIC:\s*(\S+)", f.read_text())
        if m:
            return m.group(1)
    return "NA"


def aln_widths(gene):
    def width(p):
        if not p.exists():
            return 0
        w, seen = 0, False
        for ln in p.read_text().splitlines():
            if ln.startswith(">"):
                if seen:
                    break
                seen = True
            elif seen:
                w += len(ln.strip())
        return w
    return width(FAM / gene / f"{gene}.aln.faa"), width(FAM / gene / f"{gene}.trim.faa")


# ---------- tree drawing (for tanglegrams) ----------
def layout(tree):
    """return {name: (x, y)} for terminals and a draw() list of segments."""
    tree.ladderize()
    terms = tree.get_terminals()
    yo, xo = {}, {}
    for i, t in enumerate(terms):
        yo[id(t)] = i

    def xrec(cl, x0):
        x = x0 + (cl.branch_length or 0.0)
        xo[id(cl)] = x
        for ch in cl.clades:
            xrec(ch, x)
    xrec(tree.root, 0.0)

    def yfill(cl):
        if cl.is_terminal():
            return yo[id(cl)]
        ys = [yfill(ch) for ch in cl.clades]
        yo[id(cl)] = sum(ys) / len(ys)
        return yo[id(cl)]
    yfill(tree.root)
    segs = []

    def collect(cl):
        px = xo[id(cl)]
        for ch in cl.clades:
            cx, cy = xo[id(ch)], yo[id(ch)]
            segs.append(((px, cx), (cy, cy)))
            collect(ch)
        if cl.clades:
            cys = [yo[id(ch)] for ch in cl.clades]
            segs.append(((px, px), (min(cys), max(cys))))
    collect(tree.root)
    xmax = max(xo.values()) or 1.0
    tip_xy = {t.name: (xo[id(t)], yo[id(t)]) for t in terms}
    return tip_xy, segs, xmax, len(terms)


def draw_panel(ax, tree, x0, span, mirror, ntip_ref):
    """draw tree scaled into [x0, x0+span]; return {name: y}."""
    tip_xy, segs, xmax, n = layout(tree)
    ys = {}
    for (xs, ysg) in segs:
        sx = [x0 + (span * (x / xmax) if not mirror else span * (1 - x / xmax))
              for x in xs]
        ax.plot(sx, ysg, color="black", lw=0.7, zorder=2)
    for name, (x, y) in tip_xy.items():
        sp = sp_of(name)
        px = x0 + (span * (x / xmax) if not mirror else span * (1 - x / xmax))
        ax.plot(px, y, "o", ms=3, color=SP_COL[sp], mec="black", mew=0.3, zorder=4)
        ys[name] = y
    return ys, n


def tanglegram(genes_out, gene, leftT, rightT, left_lab, right_lab, connect_map=None):
    """generic 2-panel tanglegram. connect_map: dict left_name->right_name (or None=identity)."""
    fig, ax = plt.subplots(figsize=(5.6, max(2.2, 0.32 * len(leftT.get_terminals()) + 1)))
    ysL, nL = draw_panel(ax, leftT, 0.03, 0.34, mirror=False, ntip_ref=0)
    ysR, nR = draw_panel(ax, rightT, 0.63, 0.34, mirror=True, ntip_ref=0)
    xL_tip, xR_tip = 0.03 + 0.34, 0.63
    for lname, ly in ysL.items():
        rname = lname if connect_map is None else connect_map.get(lname)
        if rname is None or rname not in ysR:
            continue
        ry = ysR[rname]
        ax.plot([xL_tip, xR_tip], [ly, ry], color=SP_COL[sp_of(lname)],
                lw=0.6, alpha=0.6, zorder=1)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.6, max(nL, nR) - 0.4)
    ax.axis("off")
    ax.text(0.03 + 0.17, max(nL, nR) - 0.1, left_lab, ha="center", fontsize=7,
            fontweight="bold")
    ax.text(0.63 + 0.17, max(nL, nR) - 0.1, right_lab, ha="center", fontsize=7,
            fontweight="bold")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(genes_out / f"{gene}_{left_lab}_vs_{right_lab}.{ext}".replace(" ", "_"), dpi=300)
    plt.close(fig)


# ---------- main loop ----------
species_tree = Phylo.read(StringIO(SPECIES_NWK), "newick")
rows = []
for gene in GENES:
    iq_f = FAM / gene / "iqtree" / f"{gene}.treefile"
    rx_f = FAM / gene / "raxml" / f"{gene}.raxml.support"
    if not (iq_f.exists() and rx_f.exists()):
        print(f"[{gene}] missing tree, skip")
        continue
    iqT, rxT = read_tree(iq_f), read_tree(rx_f)
    iq_txt, rx_txt = iq_f.read_text(), rx_f.read_text()
    tips = sorted(t.name for t in iqT.get_terminals())
    allset = frozenset(tips)

    # (3) cophenetic matrices + correlation
    Mi, Mr = cophenetic(iqT, tips), cophenetic(rxT, tips)
    iu = np.triu_indices(len(tips), 1)
    r_pear, _ = pearsonr(Mi[iu], Mr[iu])
    r_spear, _ = spearmanr(Mi[iu], Mr[iu])
    for eng, M in (("iqtree", Mi), ("raxml", Mr)):
        with open(OUT / f"{gene}_cophenetic_{eng}.tsv", "w") as fh:
            fh.write("\t" + "\t".join(tips) + "\n")
            for i, t in enumerate(tips):
                fh.write(t + "\t" + "\t".join(f"{v:.6f}" for v in M[i]) + "\n")
    # scatter
    fig, ax = plt.subplots(figsize=(3.0, 3.0))
    ax.scatter(Mr[iu], Mi[iu], s=10, color="#0072B2", alpha=0.7, edgecolor="none")
    lim = max(Mr[iu].max(), Mi[iu].max()) * 1.05 or 1
    ax.plot([0, lim], [0, lim], "--", color="#888888", lw=0.7)
    ax.set_xlim(0, lim); ax.set_ylim(0, lim)
    ax.set_xlabel("RAxML-NG patristic dist.")
    ax.set_ylabel("IQ-TREE patristic dist.")
    ax.set_title(f"{gene}  r={r_pear:.3f}", loc="left", fontsize=8, fontweight="bold")
    fig.tight_layout()
    fig.savefig(OUT / f"{gene}_cophenetic_scatter.pdf", dpi=300)
    plt.close(fig)

    # RF distance
    rf, nb1, nb2 = rf_distance(iqT, rxT, allset)
    rf_max = nb1 + nb2
    nrf = rf / rf_max if rf_max else 0.0

    # (1) tanglegram RAxML vs IQ-TREE — root both on the tomato ref so the
    # (identical) unrooted topology is displayed the same way in both panels
    ref_tip = next(t for t in tips if t.startswith("REF"))
    rxR, iqR = read_tree(rx_f), read_tree(iq_f)
    rxR.root_with_outgroup(ref_tip)
    iqR.root_with_outgroup(ref_tip)
    tanglegram(OUT, gene, rxR, iqR, "RAxML-NG", "IQ-TREE")

    # (2) tanglegram gene tree vs species tree (connect each tip to its species)
    cmap = {name: (None if sp_of(name) == "REF" else sp_of(name)) for name in tips}
    tanglegram(OUT, gene, read_tree(iq_f), Phylo.read(StringIO(SPECIES_NWK), "newick"),
               "gene tree", "species tree", connect_map=cmap)

    aw, tw = aln_widths(gene)
    rows.append({
        "gene": gene, "n_taxa": len(tips), "aln_cols": aw, "trim_cols": tw,
        "iqtree_model": best_model(gene),
        "mean_UFBoot": round(mean_support(iq_txt, iqtree=True), 1),
        "mean_RAxML_BS": round(mean_support(rx_txt), 1),
        "RF_raxml_iqtree": rf, "RF_max": rf_max, "normRF": round(nrf, 3),
        "cophenetic_pearson_r": round(r_pear, 4),
        "cophenetic_spearman_r": round(r_spear, 4),
    })
    print(f"[{gene}] n={len(tips)} model={best_model(gene)} RF={rf}/{rf_max} "
          f"copheneticR={r_pear:.3f}")

# congruence summary table
cols = ["gene", "n_taxa", "aln_cols", "trim_cols", "iqtree_model",
        "mean_UFBoot", "mean_RAxML_BS", "RF_raxml_iqtree", "RF_max", "normRF",
        "cophenetic_pearson_r", "cophenetic_spearman_r"]
with open(TAB / "Table5_GAME_tree_congruence.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for r in rows:
        w.writerow(r)
try:
    import openpyxl  # noqa
    import pandas as pd
    pd.DataFrame(rows, columns=cols).to_excel(
        TAB / "Table5_GAME_tree_congruence.xlsx", index=False)
except Exception as e:
    print("xlsx skipped:", e)

print(f"\nwrote {len(rows)} genes -> {OUT}")
print(f"congruence table -> {TAB/'Table5_GAME_tree_congruence.tsv'}")
