#!/usr/bin/env python
"""Paper 1 — figure set for the Gilo-vs-Shum organ frequency contrast at GAME loci.

Reads the outputs of scripts/40_organ_frequency_contrast.py and renders the full
set of display items the candidate-locus result supports. Nothing here recomputes
statistics; it only visualises the per-gene table, the per-SNP values, and the
genome-wide background null already written to disk.

Inputs:
  results/tables/Table_P1_organ_contrast.tsv          per-gene contrast + stats
  results/source_data/organ_contrast_per_snp.tsv      per-SNP p/delta/F_ST
  results/source_data/_bg_win_fst.npy                 background window-mean F_ST null

Outputs (results/figures/):
  Fig_P1_organ_contrast_A_genefst.{pdf,png}           per-gene F_ST vs background
  Fig_P1_organ_contrast_B_pbs_partition.{pdf,png}     Gilo vs Shum PBS partition
  Fig_P1_organ_contrast_C_delta.{pdf,png}             per-SNP delta at each locus
  Fig_P1_organ_contrast_D_chr7cluster.{pdf,png}       chr7 GAME cluster zoom
  Fig_P1_organ_contrast_E_freqtraj.{pdf,png}          wild->organ frequency shift
  Fig_P1_organ_contrast_F_null.{pdf,png}              background null + gene means
  Fig_P1_organ_contrast_composite.{pdf,png}           6-panel composite
"""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables/Table_P1_organ_contrast.tsv"
SNP = ROOT / "results/source_data/organ_contrast_per_snp.tsv"
BGNPY = ROOT / "results/source_data/_bg_win_fst.npy"
FIGDIR = ROOT / "results/figures"

DELTA_FLOOR = 0.35
FST_FLOOR = 0.15

# organ palette: Gilo = fruit (warm), Shum = leaf (green), wild = grey
C_GILO = "#c1442e"
C_SHUM = "#2e7d4f"
C_WILD = "#8a8a8a"
C_BG = "#b9c4d0"

# Paper 1 font override: Times New Roman 10 pt, serif.
plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150,
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
})

# panel-letter styling (global rule: lowercase bold, top-left, 11 pt)
PANEL_KW = dict(fontsize=11, fontweight="bold", va="top", ha="right")


def panel_letter(ax, letter):
    ax.text(-0.08, 1.12, letter, transform=ax.transAxes, **PANEL_KW)


def load_genes():
    rows = []
    with TAB.open() as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            rows.append(ln.rstrip("\n").split("\t"))
    hdr = rows[0]
    out = []
    for r in rows[1:]:
        d = dict(zip(hdr, r))
        for k in ("gene_fst_gs", "mean_snp_fst", "max_delta", "pbs_gilo",
                  "pbs_shum", "emp_p", "holm_p", "bh_p"):
            d[k] = float(d[k]) if d.get(k) not in (None, "", "NA") else np.nan
        for k in ("n_snp", "n_snp_above_floor", "start", "end"):
            d[k] = int(d[k]) if d.get(k) not in (None, "", "NA") else 0
        out.append(d)
    return out


def load_snps():
    d = {}
    with SNP.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            g = row["gene"]
            d.setdefault(g, []).append((
                int(row["pos"]), float(row["p_gilo"]), float(row["p_shum"]),
                float(row["p_anguivi"]), float(row["delta"]),
                float(row["fst_gilo_shum"])))
    return {g: np.array(v) for g, v in d.items()}


def savefig(fig, stem):
    for ext in ("pdf", "png"):
        fig.savefig(FIGDIR / f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def panel_genefst(ax, genes, bg):
    g = [r for r in genes if r["n_snp"] > 0]
    g.sort(key=lambda r: r["gene_fst_gs"])
    names = [r["gene"] for r in g]
    vals = [r["gene_fst_gs"] for r in g]
    y = np.arange(len(g))
    med = float(np.median(bg))
    p95 = float(np.percentile(bg, 95))
    ax.axvspan(0, p95, color=C_BG, alpha=0.35, zorder=0,
               label="genome background (0–95th pct)")
    ax.axvline(med, color="#5a6b7b", ls="--", lw=0.8, zorder=1,
               label=f"background median {med:.3f}")
    cols = [C_GILO if r["pbs_gilo"] > r["pbs_shum"] else C_SHUM for r in g]
    ax.barh(y, vals, color=cols, edgecolor="black", lw=0.4, zorder=2)
    for yi, r in zip(y, g):
        # reviewer pass (2026-11-03): significance star keyed to BH-FDR, not raw emp_p.
        # No locus survives correction, so no star is drawn (removes the SGT2 asterisk
        # that the raw emp_p<0.1 rule used to print).
        star = "*" if r["bh_p"] < 0.05 else ""
        ax.text(r["gene_fst_gs"] + 0.006, yi,
                f"p={r['emp_p']:.3f}{star}", va="center", fontsize=6)
    ax.set_yticks(y); ax.set_yticklabels(names)
    ax.set_xlabel(r"gene-level $F_{ST}$ (Gilo vs Shum)")
    ax.set_xlim(0, max(vals) * 1.25)
    ax.legend(loc="lower right", frameon=False, fontsize=6)


def panel_pbs(ax, genes):
    g = [r for r in genes if r["n_snp"] > 0]
    g.sort(key=lambda r: r["pbs_gilo"] - r["pbs_shum"])
    names = [r["gene"] for r in g]
    y = np.arange(len(g))
    gilo = np.array([r["pbs_gilo"] for r in g])
    shum = np.array([r["pbs_shum"] for r in g])
    ax.barh(y + 0.2, gilo, height=0.4, color=C_GILO, edgecolor="black",
            lw=0.4, label="Gilo branch (fruit)")
    ax.barh(y - 0.2, shum, height=0.4, color=C_SHUM, edgecolor="black",
            lw=0.4, label="Shum branch (leaf)")
    ax.axvline(0, color="black", lw=0.6)
    ax.set_yticks(y); ax.set_yticklabels(names)
    ax.set_xlabel("population-branch statistic (PBS) vs wild anguivi")
    ax.legend(loc="lower right", frameon=False)


def _aa_lookup():
    """(chrom,pos) -> amino-acid change, from the verified within-species variant table."""
    import csv as _csv, re as _re, pathlib as _pl
    f = _pl.Path(__file__).resolve().parents[1] / "results/tables/Table_P1_within_species_variants.tsv"
    aa = {}
    if f.exists():
        for ln in f.open():
            if ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            m = next((x for x in c if _re.fullmatch(r"[A-Z]\d+[A-Z]", x.strip())), None)
            loc = next((x for x in c if _re.fullmatch(r"chr\w+:\d+", x.strip())), None)
            if m and loc:
                ch, p = loc.split(":"); aa[(ch, int(p))] = m.strip()
    return aa


def panel_delta(ax, snps, genes):
    from adjustText import adjust_text
    order = [r["gene"] for r in sorted(
        (r for r in genes if r["n_snp"] > 0),
        key=lambda r: -r["max_delta"])]
    chrom_of = {r["gene"]: r["chrom"] for r in genes}
    aa = _aa_lookup()
    x = np.arange(len(order))
    ax.axhline(DELTA_FLOOR, color="#b3402a", ls="--", lw=0.9,
               label=f"detection floor δ={DELTA_FLOOR}")
    texts, pts_x, pts_y, all_x, all_y, specs, count_texts = [], [], [], [], [], [], []
    for xi, gname in enumerate(order):
        arr = snps.get(gname)
        if arr is None:
            continue
        pos = arr[:, 0]; d = arr[:, 4]
        jit = (np.random.RandomState(xi).rand(len(d)) - 0.5) * 0.55
        above = d >= DELTA_FLOOR
        xs = np.full(len(d), xi) + jit
        ax.scatter(xs, d, s=6, c=np.where(above, C_GILO, "#9aa7b4"),
                   alpha=0.6, edgecolors="none")
        all_x.extend(xs.tolist()); all_y.extend(d.tolist())
        nfl = int(above.sum())
        if nfl:
            count_texts.append(ax.text(xi, 0.96, f"{nfl}", ha="center", fontsize=6, color=C_GILO))
        # label rule: the single highest-delta SNP per locus, plus the SGT2 missense
        # variant Q499R (discussed in Results). Labelled SNPs at one locus within 5 kb
        # of each other are labelled once as a block (locus + position range).
        ch = chrom_of.get(gname, "")
        idx = set()
        if len(d):
            idx.add(int(np.argmax(d)))
        idx.update(i for i in range(len(d)) if aa.get((ch, int(pos[i]))) == "Q499R")
        idx = sorted(idx, key=lambda i: pos[i])
        blocks, cur = [], [idx[0]] if idx else []
        for i in idx[1:]:
            if pos[i] - pos[cur[-1]] <= 5000:
                cur.append(i)
            else:
                blocks.append(cur); cur = [i]
        if cur:
            blocks.append(cur)
        for b in blocks:
            if len(b) > 1:
                lab = f"{gname} {ch}:{pos[b[0]]/1000:.0f}\u2013{pos[b[-1]]/1000:.0f} kb"
                i = max(b, key=lambda k: d[k])
            else:
                i = b[0]
                lab = (f"{gname} {aa[(ch, int(pos[i]))]}" if (ch, int(pos[i])) in aa
                       else f"{ch}:{pos[i]/1000:.0f} kb")
            specs.append((xi, xs[i], d[i], lab))
    # deterministic placement: axes limits and legend fixed first so every obstacle is
    # known; each label starts just above its SNP and takes the first candidate (rising
    # rows x small horizontal offsets) whose box clears all data points, the red counts,
    # the legend and every label already placed. Leaders run behind white-backed text.
    ax.set_xlim(-0.6, len(order) - 0.4); ax.set_ylim(0, 1.0)
    leg = ax.legend(loc="upper right", frameon=False)
    r = ax.figure.canvas.get_renderer()
    pts_disp = ax.transData.transform(np.column_stack([all_x, all_y]))
    ax_box = ax.get_window_extent(r)
    fixed = [t.get_window_extent(r).expanded(1.1, 1.3) for t in count_texts]
    fixed.append(leg.get_window_extent(r))
    placed = []
    def clear(raw):
        bb = raw.expanded(1.12, 1.15)            # clearance from other labels/obstacles
        # the real box (+3 px; the white backing pads ~1 px) must stay inside the axes; it may
        # overhang the right axis end slightly into the gap before panel d (as before)
        if not (raw.x0 >= ax_box.x0 + 3 and raw.x1 <= ax_box.x1 + 25 and raw.y1 <= ax_box.y1):
            return False
        if any(bb.overlaps(o) for o in fixed + placed):
            return False
        inside = ((pts_disp[:, 0] >= bb.x0) & (pts_disp[:, 0] <= bb.x1) &
                  (pts_disp[:, 1] >= bb.y0) & (pts_disp[:, 1] <= bb.y1))
        return not inside.any()
    # rows cycle by column so neighbouring columns use different heights; a locus's
    # second label sits one row higher (labels stacked in the order of their SNPs, so
    # leaders do not cross); sub-floor loci are labelled low, below the floor line.
    tiers = [0.74, 0.66, 0.58]
    seen = {}
    for xi, xp, yp, lab in sorted(specs, key=lambda t: (t[0], t[2])):
        k = seen.get(xi, 0); seen[xi] = k + 1
        t = ax.text(xi, yp, lab, fontsize=5.5, color="#333333", ha="center", va="bottom",
                    zorder=3, bbox=dict(fc="white", ec="none", pad=0.15, alpha=0.9))
        if yp < DELTA_FLOOR:
            seed = 0.24 if xi % 2 == 1 else 0.17
            ys = [seed + dy for dy in (0, 0.03, -0.03, 0.06, -0.06, 0.09, -0.09)
                  if 0.04 <= seed + dy <= DELTA_FLOOR - 0.06]
            dxs = (0.2, -0.2, 0.6, -0.6, -1.0, 1.0, -1.4)
        else:
            seed = max(tiers[xi % 3] + 0.10 * k, yp + 0.05)
            ys = list(np.arange(seed, 0.94, 0.02))
            dxs = (0.6, 0.75, 0.9, 1.05) if xi == 0 else (0.0, 0.4, -0.4, 0.8, -0.8)
        ok = False
        for ty in ys:
            for dx in dxs:
                t.set_position((xi + dx, ty))
                if clear(t.get_window_extent(r)):
                    ok = True; break
            if ok:
                break
        if not ok:
            # fallback (2026-12-22, 9-locus set: wider columns move the fixed offsets onto data): a finer,
            # wider grid on the same side of the floor; same clearance rules
            lo, hi = (0.04, DELTA_FLOOR - 0.06) if yp < DELTA_FLOOR else (yp + 0.05, 0.94)
            for ty in np.arange(lo, hi, 0.02):
                for dx in sorted(np.arange(-1.6, 1.61, 0.1), key=abs):
                    t.set_position((xi + dx, ty))
                    if clear(t.get_window_extent(r)):
                        ok = True; break
                if ok:
                    break
        assert ok, f"Fig 8c: no clear position for label {lab!r}"
        placed.append(t.get_window_extent(r).expanded(1.28, 1.15))   # wider label-label gap
        texts.append(t); pts_x.append(xp); pts_y.append(yp)
    boxes = [t.get_window_extent(r) for t in texts]
    assert not any(boxes[a].overlaps(boxes[b]) for a in range(len(boxes))
                   for b in range(a + 1, len(boxes))), "Fig 8c labels overlap"
    for sp in ax.spines.values():                          # axis lines above label backing
        sp.set_zorder(5)
    for t, xp, yp in zip(texts, pts_x, pts_y):              # thin grey leader, no head
        tx, ty = t.get_position()
        ax.plot([xp, tx], [yp, ty], color="#7f8c99", lw=0.4, zorder=1)
    ax.set_xticks(x); ax.set_xticklabels(order, rotation=45, ha="right")
    ax.set_ylabel(r"per-SNP $\delta = |p_{Gilo}-p_{Shum}|$")


def panel_chr7(ax, snps, genes):
    # chr7 GAME cluster: GAME1/2/6/11 ~97.4-97.96 Mb
    cluster = [r for r in genes if r["chrom"] == "chr7" and r["n_snp"] > 0
               and 9.0e7 < r["start"] < 1.0e8]
    cluster.sort(key=lambda r: r["start"])
    if not cluster:
        ax.set_visible(False)
        return
    band = ["#f0e2df", "#e6eef0"]
    for i, r in enumerate(cluster):
        ax.axvspan(r["start"] / 1e6, r["end"] / 1e6,
                   color=band[i % 2], zorder=0)
        arr = snps.get(r["gene"])
        if arr is None:
            continue
        pos = arr[:, 0] / 1e6
        fst = arr[:, 5]
        ax.scatter(pos, fst, s=8, color="#33475a", alpha=0.7,
                   edgecolors="none", zorder=2)
        ax.text((r["start"] + r["end"]) / 2 / 1e6, 0.98, r["gene"],
                ha="center", va="top", fontsize=6, rotation=90)
    ax.axhline(FST_FLOOR, color="#b3402a", ls="--", lw=0.9,
               label=f"$F_{{ST}}$ floor {FST_FLOOR}")
    ax.set_xlabel("chr7 position (Mb)")
    ax.set_ylabel(r"per-SNP $F_{ST}$")
    ax.set_ylim(0, 1.0)
    ax.legend(loc="upper left", frameon=False)


def panel_freqtraj(ax, snps, genes):
    # top Gilo-biased and top Shum-biased genes: wild -> organ allele-freq shift
    g = [r for r in genes if r["n_snp"] > 0]
    gilo_top = max(g, key=lambda r: r["pbs_gilo"] - r["pbs_shum"])
    # reviewer pass (2026-11-03): the Shum/leaf exemplar is drawn from the chr7 GAME
    # cluster (the leaf-branch block) EXCLUDING GAME7, which is an isolated chr7 locus
    # at ~116 Mb rather than part of the 97 Mb leaf cluster and was an incidental pick.
    chr7_cluster = [r for r in g if r["chrom"] == "chr7" and r["gene"] != "GAME7"]
    shum_pool = chr7_cluster if chr7_cluster else g
    shum_top = max(shum_pool, key=lambda r: r["pbs_shum"] - r["pbs_gilo"])
    picks = [(gilo_top, C_GILO, "Gilo-biased"), (shum_top, C_SHUM, "Shum-biased")]
    xlab = ["wild\n(anguivi)", "Gilo\n(fruit)", "Shum\n(leaf)"]
    for r, col, tag in picks:
        arr = snps.get(r["gene"])
        if arr is None:
            continue
        # focus on the most divergent SNPs at the locus
        d = arr[:, 4]
        sel = d >= np.percentile(d, 75)
        pa = arr[sel, 3]; pg = arr[sel, 1]; ps = arr[sel, 2]
        for k in range(sel.sum()):
            ax.plot([0, 1, 2], [pa[k], pg[k], ps[k]], color=col, alpha=0.18,
                    lw=0.7)
        ax.plot([0, 1, 2], [np.mean(pa), np.mean(pg), np.mean(ps)], color=col,
                lw=2.2, marker="o", label=f"{r['gene']} ({tag})")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(xlab)
    ax.set_ylabel("alt-allele frequency (top-quartile δ SNPs)")
    ax.set_ylim(-0.02, 1.02)
    ax.legend(loc="upper right", frameon=False)


def panel_null(ax, genes, bg):
    # reviewer pass (2026-11-03): plot the SAME ratio-of-sums gene F_ST the empirical p
    # is taken on (gene_fst_gs), against the ratio-of-sums background-window null (bg),
    # not the window-mean statistic used before.
    ax.hist(bg, bins=40, color=C_BG, edgecolor="white", lw=0.3)
    g = [r for r in genes if r["n_snp"] > 0]
    for r in g:
        col = C_GILO if r["pbs_gilo"] > r["pbs_shum"] else C_SHUM
        ax.axvline(r["gene_fst_gs"], color=col, lw=1.0, alpha=0.85)
    top = max(g, key=lambda r: r["gene_fst_gs"])
    ax.axvline(top["gene_fst_gs"], color="black", lw=1.4)
    ax.text(top["gene_fst_gs"] + 0.01, ax.get_ylim()[1] * 0.9, top["gene"],
            fontsize=6, ha="left", va="center")
    ax.set_xlabel(r"gene-level ratio-of-sums $F_{ST}$")
    ax.set_ylabel("background windows")
    handles = [Patch(color=C_GILO, label="Gilo-biased locus"),
               Patch(color=C_SHUM, label="Shum-biased locus")]
    ax.legend(handles=handles, loc="upper right", frameon=False)


def main():
    genes = load_genes()
    snps = load_snps()
    bg = np.load(BGNPY)
    FIGDIR.mkdir(parents=True, exist_ok=True)

    # ---- standalone panels ----
    fig, ax = plt.subplots(figsize=(5.0, 3.6)); panel_genefst(ax, genes, bg)
    savefig(fig, "Fig_P1_organ_contrast_A_genefst")

    fig, ax = plt.subplots(figsize=(5.0, 3.6)); panel_pbs(ax, genes)
    savefig(fig, "Fig_P1_organ_contrast_B_pbs_partition")

    fig, ax = plt.subplots(figsize=(5.6, 3.4)); panel_delta(ax, snps, genes)
    savefig(fig, "Fig_P1_organ_contrast_C_delta")

    fig, ax = plt.subplots(figsize=(5.6, 3.2)); panel_chr7(ax, snps, genes)
    savefig(fig, "Fig_P1_organ_contrast_D_chr7cluster")

    fig, ax = plt.subplots(figsize=(4.4, 3.4)); panel_freqtraj(ax, snps, genes)
    savefig(fig, "Fig_P1_organ_contrast_E_freqtraj")

    fig, ax = plt.subplots(figsize=(4.6, 3.2)); panel_null(ax, genes, bg)
    savefig(fig, "Fig_P1_organ_contrast_F_null")

    # ---- composite ----
    fig, axes = plt.subplots(2, 3, figsize=(16, 9.2))
    # physical grid follows caption letter order A-F in reading order
    panel_genefst(axes[0, 0], genes, bg)   # A
    panel_pbs(axes[0, 1], genes)           # B
    panel_delta(axes[0, 2], snps, genes)   # C
    panel_chr7(axes[1, 0], snps, genes)    # D
    panel_freqtraj(axes[1, 1], snps, genes)  # E
    panel_null(axes[1, 2], genes, bg)      # F
    for ax, letter in zip(
            (axes[0, 0], axes[0, 1], axes[0, 2],
             axes[1, 0], axes[1, 1], axes[1, 2]),
            ("a", "b", "c", "d", "e", "f")):
        panel_letter(ax, letter)
    # No suptitle (global rule): the caption carries the descriptive title.
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    savefig(fig, "Fig_P1_organ_contrast_composite")

    print("wrote figures to", FIGDIR)
    for r in sorted((r for r in genes if r["n_snp"] > 0),
                    key=lambda x: -(x["pbs_gilo"] - x["pbs_shum"])):
        bias = "Gilo" if r["pbs_gilo"] > r["pbs_shum"] else "Shum"
        print(f"  {r['gene']:7s} Fst={r['gene_fst_gs']:.3f} "
              f"PBSg={r['pbs_gilo']:+.3f} PBSs={r['pbs_shum']:+.3f} -> {bias}")


if __name__ == "__main__":
    main()
