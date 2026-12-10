#!/usr/bin/env python
"""Paper 1 — molecular route of independent Solanum domestications at GAME loci
(convergence vs lineage-specificity).

Two domesticated genomes are in the pathway set — S. aethiopicum and S. macrocarpon
— on independent branches of (((aethiopicum, anguivi), macrocarpon), torvum); anguivi
is aethiopicum's wild progenitor, torvum the outgroup. Melongena (the third African
domestication) is NOT in the pathway ortholog set, so a species-level three-way
convergence p-value is not defined; this is a 2.5-way, DESCRIPTIVE design (guardrail).

What the data support rigorously:

(1) BRANCH SUBSTITUTION BURDEN. Fitch-parsimony ancestral reconstruction on the fixed
    tree, counting amino-acid substitutions on each independent domesticated terminal
    branch. RESULT (empirical): aethiopicum's GAME orthologs are essentially identical
    to wild anguivi (0-2 aa/family) — aethiopicum's domestication carries NO protein-
    coding signature; its signal is allele-frequency / regulatory (see the organ
    frequency contrast, README 12). macrocarpon carries lineage-specific coding
    substitutions (a handful to ~30 per family).

(2) SITE-LEVEL CONVERGENT SUBSTITUTION. 'Both-changed' columns = substitution on BOTH
    independent branches; convergent = same terminal residue, divergent = different.
    Because aethiopicum has ~0 coding substitutions, both-changed sites are structurally
    absent (K approaches 0): there is NO protein-level convergence to test. Reported as
    a negative result, not a forced p-value. If K>0 a permutation null is run.

(3) LOCUS-LEVEL TRIANGULATION. The honest 'convergence' read is whether the SAME GAME
    loci are implicated across independent domestications, even when the molecular level
    differs. Three independent axes per family: macrocarpon coding-substitution burden;
    aethiopicum organ-frequency divergence (gene F_ST, README 12); pathway selection
    signal (RELAX intensification k / BUSTED). Overlap is DESCRIPTIVE (10-gene pathway,
    no powered hypergeometric null) — reported with that caveat.

Inputs:
  results/game_selection/_pathway/<FAM>/<FAM>.pep.aln.faa   protein ortholog alignments
  results/tables/Table_P1_organ_contrast.tsv                aethiopicum organ F_ST
  results/source_data/Fig10_selection_summary.csv           RELAX/BUSTED per family
Outputs:
  results/tables/Table_P1_convergence.tsv                   integrated per-family table
  results/source_data/convergence_bothchanged_sites.tsv     both-changed columns (if any)
  results/figures/Fig_P1_convergence_{A_branch,B_triangulate,composite}.{pdf,png}
"""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SELDIR = ROOT / "results/game_selection/_pathway"
ORGAN = ROOT / "results/tables/Table_P1_organ_contrast.tsv"
SELCSV = ROOT / "results/source_data/Fig10_selection_summary.csv"
TAB = ROOT / "results/tables/Table_P1_convergence.tsv"
SITES = ROOT / "results/source_data/convergence_bothchanged_sites.tsv"
FIGDIR = ROOT / "results/figures"

# NOTE (2026-11-14): GAME18 has no S. torvum ortholog (torvum lost it), so the loop below computes it as a
# 3-taxon unpolarised reconstruction (has_outgroup 0, aeth 3 / mac 3). That value is SUPERSEDED: GAME18 is
# polarised separately against the full-length tomato ortholog UniProt A0A3Q7EZV4 (= Solyc02g065670, 391 aa;
# root forced to tomato, MAFFT --auto, 384 scored columns) -> has_outgroup 1, aeth 0, mac 5 (doc 35). The
# committed Table_P1_convergence.tsv / Table6 carry the tomato-polarised GAME18 (and the README-30 GAME7 = 4),
# not the raw 3-taxon output of this script; re-apply those overrides if re-running.
FAMILIES = ["GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11", "GAME18",
            "SGT1", "SGT2", "SGT3"]
AA = set("ACDEFGHIKLMNPQRSTVWY")
N_PERM = 10000
RNG = np.random.RandomState(20260913)

C_AETH = "#c1442e"
C_MAC = "#3f5fa8"
C_SEL = "#5a8f3c"

# Paper 1 font override: Times New Roman 10 pt, serif.
plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150,
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
})


def read_aln(path):
    seqs, name = {}, None
    for ln in path.read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:].strip().split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def fitch(sets):
    inter = set.intersection(*sets)
    return inter if inter else set.union(*sets)


def reconstruct(seqs):
    A = seqs["aethiopicum"]; N = seqs["anguivi"]; M = seqs["macrocarpon"]
    T = seqs.get("torvum"); has_out = T is not None
    aeth_sub = mac_sub = both = conv = div = parallel = 0
    records = []
    ncol = 0
    for i in range(len(A)):
        a, n, m = A[i], N[i], M[i]; t = T[i] if has_out else None
        res = [a, n, m] + ([t] if has_out else [])
        if any(x not in AA for x in res):
            continue
        ncol += 1
        if has_out:
            s_n1 = fitch([{a}, {n}])
            s_n2 = fitch([s_n1, {m}])
            s_root = fitch([s_n2, {t}])
            root = t if t in s_root else min(s_root)
            anc2 = root if root in s_n2 else min(s_n2)
            anc1 = anc2 if anc2 in s_n1 else min(s_n1)
        else:
            s_c = fitch([{a}, {n}, {m}]); anc1 = anc2 = min(s_c)
        sa, sm = a != anc1, m != anc2
        aeth_sub += sa; mac_sub += sm
        if sa and sm:
            both += 1
            if a == m:
                conv += 1
                if anc1 != anc2:
                    parallel += 1
                klass = "parallel" if anc1 != anc2 else "convergent_sameanc"
            else:
                div += 1; klass = "divergent"
            records.append((i, a, anc1, m, anc2, klass, int(has_out)))
    return dict(n_cols=ncol, has_out=has_out, aeth_sub=aeth_sub, mac_sub=mac_sub,
                both=both, conv=conv, div=div, parallel=parallel), records


def load_organ_fst():
    d = {}
    with ORGAN.open() as fh:
        for ln in fh:
            if ln.startswith("#") or ln.startswith("gene\t"):
                continue
            f = ln.rstrip("\n").split("\t")
            try:
                d[f[0]] = float(f[6])   # gene_fst_gs
            except (IndexError, ValueError):
                pass
    return d


def load_selection():
    relax_k, busted_q = {}, {}
    with SELCSV.open() as fh:
        for row in csv.DictReader(fh):
            if row["layer"] != "per_family":
                continue
            u = row["unit"]
            try:
                relax_k[u] = float(row["relax_k"])
            except (ValueError, KeyError):
                pass
            try:
                busted_q[u] = float(row["busted_q_BH"])
            except (ValueError, KeyError):
                pass
    return relax_k, busted_q


def savefig(fig, stem):
    for ext in ("pdf", "png"):
        fig.savefig(FIGDIR / f"{stem}.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    per_family = {}
    all_records = []
    pool_aeth, pool_mac = [], []
    for fam in FAMILIES:
        aln = SELDIR / fam / f"{fam}.pep.aln.faa"
        if not aln.exists():
            continue
        counts, records = reconstruct(read_aln(aln))
        per_family[fam] = counts
        for r in records:
            all_records.append((fam,) + r)
            if r[6]:  # has_out
                pool_aeth.append(r[1]); pool_mac.append(r[3])

    K = len(pool_aeth)
    obs = int(np.sum(np.array(pool_aeth) == np.array(pool_mac))) if K else 0
    if K > 0:
        m = np.array(pool_mac); a = np.array(pool_aeth)
        null = np.empty(N_PERM, int)
        mm = m.copy()
        for k in range(N_PERM):
            RNG.shuffle(mm); null[k] = int(np.sum(a == mm))
        perm_p = (np.sum(null >= obs) + 1) / (N_PERM + 1)
    else:
        perm_p = float("nan")

    organ = load_organ_fst()
    relax_k, busted_q = load_selection()

    # ---- sites table ----
    with SITES.open("w") as o:
        o.write("family\taln_col\taeth_res\taeth_anc\tmac_res\tmac_anc\tclass\t"
                "has_outgroup\n")
        for r in all_records:
            o.write("\t".join(str(x) for x in r) + "\n")

    # ---- integrated summary table ----
    with TAB.open("w") as o:
        o.write("# GAME pathway: molecular route of independent domestications "
                "(aethiopicum vs macrocarpon)\n")
        o.write("# tree (((aeth,anguivi),macrocarpon),torvum); Fitch-parsimony "
                "ancestors; 2.5-way DESCRIPTIVE design (melongena not in ortholog "
                "set)\n")
        o.write(f"# SITE-LEVEL CONVERGENCE: both-changed K={K} across 4-taxon "
                f"families; convergent(same residue)={obs}; "
                f"perm_p={perm_p if K else 'NA (K=0, no coding change on the '}"
                f"{'' if K else 'aethiopicum branch -> convergence structurally absent)'}\n")
        o.write("# organ_fst = aethiopicum Gilo-vs-Shum gene F_ST (README 12); "
                "relax_k, busted_q = pathway selection (Fig10)\n")
        cols = ["family", "n_cols", "has_outgroup", "aeth_branch_sub",
                "mac_branch_sub", "both_changed", "convergent", "divergent",
                "organ_fst", "relax_k", "busted_q"]
        o.write("\t".join(cols) + "\n")
        for fam in FAMILIES:
            c = per_family.get(fam)
            if not c:
                continue
            of = organ.get(fam, float("nan"))
            rk = relax_k.get(fam, float("nan"))
            bq = busted_q.get(fam, float("nan"))
            o.write(f"{fam}\t{c['n_cols']}\t{int(c['has_out'])}\t{c['aeth_sub']}\t"
                    f"{c['mac_sub']}\t{c['both']}\t{c['conv']}\t{c['div']}\t"
                    f"{of:.4f}\t{rk:.3f}\t{bq:.4f}\n")

    # ---- Figure A: branch substitution asymmetry ----
    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    x = np.arange(len(FAMILIES))
    aeth = [per_family[f]["aeth_sub"] for f in FAMILIES]
    mac = [per_family[f]["mac_sub"] for f in FAMILIES]
    ax.bar(x - 0.2, aeth, width=0.4, color=C_AETH, edgecolor="black", lw=0.4,
           label="aethiopicum branch (vs wild anguivi)")
    ax.bar(x + 0.2, mac, width=0.4, color=C_MAC, edgecolor="black", lw=0.4,
           label="macrocarpon branch (independent domestication)")
    ax.set_xticks(x); ax.set_xticklabels(FAMILIES, rotation=45, ha="right")
    ax.set_ylabel("amino-acid substitutions on branch")
    # No baked-in title (global rule): the caption carries the descriptive title.
    ax.legend(frameon=False, loc="upper right")
    ax.text(0.02, 0.95, "aethiopicum ≈ progenitor at protein level\n"
            "(domestication signal is allele-frequency, not coding)",
            transform=ax.transAxes, fontsize=6.5, va="top", color=C_AETH)
    savefig(fig, "Fig_P1_convergence_A_branch")

    # ---- Figure B: locus-level triangulation ----
    fig, ax = plt.subplots(figsize=(6.4, 3.8))

    def norm(vals):
        v = np.array([0 if (x is None or np.isnan(x)) else x for x in vals],
                     float)
        return v / v.max() if v.max() > 0 else v
    mac_n = norm([per_family[f]["mac_sub"] for f in FAMILIES])
    org_n = norm([organ.get(f, np.nan) for f in FAMILIES])
    # selection axis = BUSTED diversifying-selection evidence (1 - q_BH). RELAX k is
    # kept in the table but NOT plotted: SGT3's k=48.4 is a non-significant
    # (relax_p=0.074) small-data long-branch blow-up and would swamp the scale.
    sel_raw = [1 - min(busted_q.get(f, 1.0), 1.0) for f in FAMILIES]
    sel_n = norm(sel_raw)
    w = 0.26
    ax.bar(x - w, mac_n, width=w, color=C_MAC, edgecolor="black", lw=0.3,
           label="macrocarpon coding substitutions")
    ax.bar(x, org_n, width=w, color=C_AETH, edgecolor="black", lw=0.3,
           label="aethiopicum organ F$_{ST}$ (Gilo vs Shum)")
    ax.bar(x + w, sel_n, width=w, color=C_SEL, edgecolor="black", lw=0.3,
           label="BUSTED diversifying selection (1 − q)")
    ax.set_xticks(x); ax.set_xticklabels(FAMILIES, rotation=45, ha="right")
    ax.set_ylabel("signal (scaled to pathway max)")
    # No baked-in title (global rule): the caption carries the descriptive title.
    ax.legend(frameon=False, loc="upper right", fontsize=6.5)
    # highlight GAME4 (lit by all three)
    gi = FAMILIES.index("GAME4")
    ax.axvspan(gi - 0.45, gi + 0.45, color="#fff2b0", alpha=0.5, zorder=0)
    savefig(fig, "Fig_P1_convergence_B_triangulate")

    # ---- composite ----
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 3.9))
    ax = axes[0]
    ax.bar(x - 0.2, aeth, width=0.4, color=C_AETH, edgecolor="black", lw=0.4,
           label="aethiopicum branch")
    ax.bar(x + 0.2, mac, width=0.4, color=C_MAC, edgecolor="black", lw=0.4,
           label="macrocarpon branch")
    ax.set_xticks(x); ax.set_xticklabels(FAMILIES, rotation=45, ha="right")
    ax.set_ylabel("branch substitutions")
    ax.text(-0.10, 1.12, "a", transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="top", ha="right")
    ax.legend(frameon=False, loc="upper right")
    ax = axes[1]
    ax.bar(x - w, mac_n, width=w, color=C_MAC, edgecolor="black", lw=0.3,
           label="mac coding subs")
    ax.bar(x, org_n, width=w, color=C_AETH, edgecolor="black", lw=0.3,
           label="aeth organ F$_{ST}$")
    ax.bar(x + w, sel_n, width=w, color=C_SEL, edgecolor="black", lw=0.3,
           label="BUSTED (1 − q)")
    ax.axvspan(gi - 0.45, gi + 0.45, color="#fff2b0", alpha=0.5, zorder=0)
    ax.set_xticks(x); ax.set_xticklabels(FAMILIES, rotation=45, ha="right")
    ax.set_ylabel("scaled signal")
    ax.text(-0.10, 1.12, "b", transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="top", ha="right")
    ax.legend(frameon=False, loc="upper right", fontsize=6.5)
    # No suptitle (global rule): the caption carries the descriptive title.
    fig.tight_layout()
    savefig(fig, "Fig_P1_convergence_composite")

    # ---- console ----
    print(f"site-level convergence: both-changed K={K}, convergent={obs}, "
          f"perm_p={perm_p}")
    print(f"{'fam':7s} {'aethSub':>7s} {'macSub':>6s} {'organFst':>8s} "
          f"{'relax_k':>7s} {'busted_q':>8s}")
    for fam in FAMILIES:
        c = per_family.get(fam)
        if not c:
            continue
        print(f"{fam:7s} {c['aeth_sub']:7d} {c['mac_sub']:6d} "
              f"{organ.get(fam, float('nan')):8.3f} "
              f"{relax_k.get(fam, float('nan')):7.2f} "
              f"{busted_q.get(fam, float('nan')):8.3f}")
    print(f"wrote {TAB}\nwrote {SITES}")


if __name__ == "__main__":
    main()
