#!/usr/bin/env python
"""Paper 1 — rate-aware coding-burden null for the macrocarpon GAME4 concentration.

README 18 (part 2) tested whether the macrocarpon-branch coding burden at GAME4 (14
substitutions) exceeds a *protein-length* expectation, distributing the observed total
across families multinomially with P(family) proportional to ungapped protein length
(expected 3.69, P = 1e-5). That null assumes every family accumulates substitutions at
the same per-residue rate — it ignores among-family substitution-rate heterogeneity
(cytochrome P450s vs glycosyltransferases evolve at very different tempos). This script
replaces the length weight with a *rate* weight estimated from each family's own
substitutions on the rest of the tree, then re-tests the GAME4 concentration.

Rate proxy: Fitch-parsimony reconstruction on the fixed tree
(((aethiopicum,anguivi),macrocarpon),torvum) counts substitutions on every branch. A
family's opportunity for macrocarpon-branch substitutions under a constant-relative-rate
null is proportional to its substitution rate, estimated from the NON-macrocarpon
branches (unbiased: independent of the quantity being tested). Two proxies:
  (M2) background = all non-macrocarpon branches (anguivi, torvum, both internals, aeth)
  (M3) shallow ingroup = aeth + anguivi terminals + the n1->n2 internal branch only
       (same shallow timescale as the macrocarpon terminal; excludes the deep, possibly
        saturated torvum/root branch).
(M1) length (reproduces README 18) is kept as the baseline.

GAME18 excluded (no torvum -> macrocarpon branch not polarisable), matching README 13/18.
Polarised total = 37 macrocarpon substitutions across 9 families.

Outputs:
  results/tables/Table_P1_coding_burden_rate_null.tsv
  results/figures/Fig_P1_coding_burden_rate_null.{pdf,png}
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
from scipy.stats import binom, chi2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SELDIR = ROOT / "results/game_selection/_pathway"
TAB = ROOT / "results/tables/Table_P1_coding_burden_rate_null.tsv"
FIGDIR = ROOT / "results/figures"

FAMILIES = ["GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11",
            "SGT1", "SGT2", "SGT3"]                       # 9 polarised (GAME18 dropped)
AA = set("ACDEFGHIKLMNPQRSTVWY")
NSIM = 100000
SEED = 20260922

# Paper 1 font override: Times New Roman 10 pt, serif.
plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150,
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
})


def read_aln(p):
    seqs, name = {}, None
    for ln in p.read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def fitch(sets):
    inter = set.intersection(*sets)
    return inter if inter else set.union(*sets)


def reconstruct(seqs):
    """Return per-branch substitution counts and ungapped aethiopicum length."""
    A, N, M, T = (seqs["aethiopicum"], seqs["anguivi"],
                  seqs["macrocarpon"], seqs["torvum"])
    c = dict(aeth=0, ang=0, mac=0, tor=0, i12=0, i2r=0)
    for i in range(len(A)):
        a, n, m, t = A[i], N[i], M[i], T[i]
        if any(x not in AA for x in (a, n, m, t)):
            continue
        s_n1 = fitch([{a}, {n}])
        s_n2 = fitch([s_n1, {m}])
        s_root = fitch([s_n2, {t}])
        root = t if t in s_root else min(s_root)
        anc2 = root if root in s_n2 else min(s_n2)          # state at n2
        anc1 = anc2 if anc2 in s_n1 else min(s_n1)          # state at n1
        c["aeth"] += a != anc1
        c["ang"] += n != anc1
        c["mac"] += m != anc2
        c["tor"] += t != root
        c["i12"] += anc1 != anc2
        c["i2r"] += anc2 != root
    c["aethL"] = len(A.replace("-", ""))
    c["background"] = c["aeth"] + c["ang"] + c["tor"] + c["i12"] + c["i2r"]
    c["shallow"] = c["aeth"] + c["ang"] + c["i12"]
    return c


def null_test(obs, weight, label, rng):
    """Multinomial null: T substitutions dropped into families ~ weight.
    Returns per-family expected + sim/binomial P(>=obs), and overall stats."""
    w = np.asarray(weight, float)
    p = w / w.sum()
    T = int(obs.sum())
    exp = T * p
    # closed-form per-family upper tail
    binom_p = np.array([binom.sf(o - 1, T, pi) for o, pi in zip(obs, p)])
    # simulation
    sim = rng.multinomial(T, p, size=NSIM)               # (NSIM, nfam)
    sim_p = (np.sum(sim >= obs, axis=0) + 1) / (NSIM + 1)
    # overall concentration: any family reaching GAME4's observed count
    gi = FAMILIES.index("GAME4")
    max_reach = (np.sum(np.any(sim >= obs[gi], axis=1)) + 1) / (NSIM + 1)
    chisq = float(np.sum((obs - exp) ** 2 / exp))
    chi_p = float(chi2.sf(chisq, df=len(obs) - 1))
    return dict(label=label, p=p, exp=exp, binom_p=binom_p, sim_p=sim_p,
                max_reach=max_reach, chisq=chisq, chi_p=chi_p, T=T)


T6 = ROOT / "results/table6_branch_subs"


def t6_alignment(f):
    """2026-12-23: the Table 6 alignments and outgroups (scripts/table6_branch_substitutions.py), so the rate proxies use
    the same polarisation as the stated-rule counts. The outgroup sequence is put in the 'torvum' slot of reconstruct():
    GAME4 tomato (of tomato+potato), GAME7 tomato Solyc07g062520, GAME2 the S. torvum chr7 copy, others S. torvum."""
    if f in ("GAME4", "GAME7"):
        a = read_aln(T6 / f"{f}.aln.faa"); a["torvum"] = a.pop("tomato"); a.pop("potato", None); return a
    if f == "GAME2":
        return read_aln(ROOT / "results/game2_torvum_chr7/GAME2_chr7.pep.aln.faa")
    return read_aln(SELDIR / f / f"{f}.pep.aln.faa")


def stated_counts():
    """S. macrocarpon-branch counts under the stated rule (Table 6 / S34 mac_branch_resolved)."""
    rows = [l.rstrip("\n").split("\t") for l in open(T6 / "Table_branch_substitutions.tsv") if not l.startswith("#")]
    h = rows[0]; d = {r[0]: int(r[h.index("mac_branch_resolved")]) for r in rows[1:]}
    return np.array([d[f] for f in FAMILIES])


def main():
    rng = np.random.default_rng(SEED)
    rec = {f: reconstruct(t6_alignment(f)) for f in FAMILIES}
    obs = stated_counts()
    length = np.array([rec[f]["aethL"] for f in FAMILIES], float)
    background = np.array([rec[f]["background"] for f in FAMILIES], float)
    shallow = np.array([rec[f]["shallow"] for f in FAMILIES], float)

    models = [
        null_test(obs, length, "M1_length", rng),
        null_test(obs, background, "M2_rate_background", rng),
        null_test(obs, shallow + 0.5, "M3_rate_shallow", rng),   # +0.5 pseudocount (no zeros)
    ]
    gi = FAMILIES.index("GAME4")

    with TAB.open("w") as o:
        o.write("# Rate-aware coding-burden null for the macrocarpon GAME4 concentration\n")
        o.write(f"# T = {int(obs.sum())} macrocarpon substitutions across 9 families under the stated rule (Table 6 / S34 "
                "mac_branch_resolved; GAME18 removed 2026-12-22). Rate proxies from the Table 6 alignments and outgroups.\n")
        o.write("# M1_length: opportunity ~ ungapped aeth protein length (reproduces "
                "README 18 part 2)\n")
        o.write("# M2_rate_background: opportunity ~ family substitutions on ALL "
                "non-macrocarpon branches (unbiased rate proxy)\n")
        o.write("# M3_rate_shallow: opportunity ~ aeth+anguivi terminals + n1->n2 "
                "internal (+0.5 pseudocount); shallow-timescale rate, excludes deep "
                "torvum branch\n")
        for m in models:
            o.write(f"# {m['label']}: GAME4 expected={m['exp'][gi]:.2f}, "
                    f"binomial P(>={obs[gi]})={m['binom_p'][gi]:.3g}, "
                    f"sim P(>={obs[gi]})={m['sim_p'][gi]:.3g}, "
                    f"any-family-reaches-{obs[gi]} P={m['max_reach']:.3g}, "
                    f"chi2={m['chisq']:.2f} GOF P={m['chi_p']:.3g}\n")
        hdr = ["family", "aeth_len", "mac_obs", "background_sub", "shallow_sub"]
        for m in models:
            lab = m["label"]
            hdr += [f"{lab}_exp", f"{lab}_binom_p", f"{lab}_sim_p"]
        o.write("\t".join(hdr) + "\n")
        for i, f in enumerate(FAMILIES):
            row = [f, f"{rec[f]['aethL']}", f"{obs[i]}",
                   f"{rec[f]['background']}", f"{rec[f]['shallow']}"]
            for m in models:
                row += [f"{m['exp'][i]:.3f}", f"{m['binom_p'][i]:.4g}",
                        f"{m['sim_p'][i]:.4g}"]
            o.write("\t".join(row) + "\n")

    # ---- figure: expected vs observed under the three nulls, GAME4 highlighted ----
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8))
    x = np.arange(len(FAMILIES))

    ax = axes[0]
    ax.bar(x, obs, width=0.6, color="#3f5fa8", edgecolor="black", lw=0.4,
           label="observed macrocarpon subs", zorder=3)
    styles = [("M1 length", "#c1442e", "o"),
              ("M2 rate (all branches)", "#5a8f3c", "s"),
              ("M3 rate (shallow)", "#d98c00", "^")]
    for m, (lab, col, mk) in zip(models, styles):
        ax.plot(x, m["exp"], mk, color=col, ms=5, lw=0, label=f"expected — {lab}",
                zorder=4)
    ax.set_xticks(x); ax.set_xticklabels(FAMILIES, rotation=45, ha="right")
    ax.set_ylabel("macrocarpon-branch substitutions")
    ax.axvspan(gi - 0.45, gi + 0.45, color="#fff2b0", alpha=0.6, zorder=0)
    ax.legend(frameon=False, loc="upper right", fontsize=6.3)
    ax.text(-0.12, 1.08, "a", transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="top", ha="right")
    # No baked-in title (global rule): the caption carries the descriptive title.

    ax = axes[1]
    labels = ["length\n(M1)", "rate, all\n(M2)", "rate, shallow\n(M3)"]
    p14 = [m["binom_p"][gi] for m in models]
    cols = ["#c1442e", "#5a8f3c", "#d98c00"]
    bars = ax.bar(np.arange(3), p14, color=cols, edgecolor="black", lw=0.4)
    ax.axhline(0.05, color="black", ls="--", lw=0.8)
    ax.text(2.4, 0.056, "P = 0.05", fontsize=6.5, ha="right")
    ax.set_yscale("log")
    ax.set_xticks(np.arange(3)); ax.set_xticklabels(labels)
    ax.set_ylabel(f"GAME4 P(≥{obs[gi]} subs)")
    for b, p in zip(bars, p14):
        ax.text(b.get_x() + b.get_width() / 2, p * 1.3, f"{p:.2g}",
                ha="center", fontsize=6.5)
    ax.text(-0.12, 1.08, "b", transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="top", ha="right")
    # No baked-in title / suptitle (global rule): the caption carries the title.
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIGDIR / f"Fig_P1_coding_burden_rate_null.{ext}",
                    bbox_inches="tight")
    plt.close(fig)

    # ---- console ----
    print(f"{'family':7s}{'obs':>4s}{'bg':>5s}{'shal':>5s}"
          f"{'  M1exp':>8s}{'M1p':>8s}{'  M2exp':>8s}{'M2p':>8s}"
          f"{'  M3exp':>8s}{'M3p':>8s}")
    for i, f in enumerate(FAMILIES):
        print(f"{f:7s}{obs[i]:4d}{rec[f]['background']:5d}{rec[f]['shallow']:5d}"
              f"{models[0]['exp'][i]:8.2f}{models[0]['binom_p'][i]:8.2g}"
              f"{models[1]['exp'][i]:8.2f}{models[1]['binom_p'][i]:8.2g}"
              f"{models[2]['exp'][i]:8.2f}{models[2]['binom_p'][i]:8.2g}")
    for m in models:
        print(f"[{m['label']}] GAME4 exp={m['exp'][gi]:.2f} "
              f"binomP(>={obs[gi]})={m['binom_p'][gi]:.3g} simP={m['sim_p'][gi]:.3g} "
              f"anyReach{obs[gi]}={m['max_reach']:.3g} chi2={m['chisq']:.2f} "
              f"GOFp={m['chi_p']:.3g}")
    print(f"wrote {TAB}")
    print(f"wrote {FIGDIR}/Fig_P1_coding_burden_rate_null.{{pdf,png}}")


if __name__ == "__main__":
    main()
