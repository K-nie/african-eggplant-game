#!/usr/bin/env python
"""Regenerate the high-resolution Paper 1 figures into figures_G3/ (vector PDF + 600-dpi LZW TIFF),
one font family throughout, lowercase panel letters, US spelling. Nothing in results/figures or
docs/manuscript is overwritten. Figures are rebuilt from their own plotting scripts and saved data.

Run a subset by name: `python scripts/g3_figures.py fig8 figS11` (default: all).
"""
from __future__ import annotations
import sys, csv, importlib.util
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from g3_export import g3_style, g3_save, panel_label   # noqa: E402

PBS_TAB = ROOT / "results/tables/Table_P1_pbs_standardized.tsv"
NPZ = ROOT / "results/source_data/_bg_win_pbs_baseline.npz"
ORGAN_TAB = ROOT / "results/tables/Table_P1_organ_contrast.tsv"
G3 = ROOT / "figures_G3"

# percentile classification palette (Okabe-Ito, colourblind-safe)
CALL_COL = {"fruit": "#D55E00", "leaf": "#0072B2", "baseline-level": "#999999"}
ELEV = 0.90


def _import(path, modname):
    spec = importlib.util.spec_from_file_location(modname, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_pbs_loci():
    """Per-locus raw PBS, baseline percentiles, and the fruit/leaf/baseline call."""
    rows = []
    with PBS_TAB.open() as fh:
        reader = csv.reader(fh, delimiter="\t")
        hdr = None
        for r in reader:
            if not r or r[0].startswith("#"):
                continue
            if hdr is None:
                hdr = r
                continue
            d = dict(zip(hdr, r))
            rows.append(dict(gene=d["gene"],
                             pbs_gilo=float(d["pbs_gilo"]), pbs_shum=float(d["pbs_shum"]),
                             pctl_gilo=float(d["pctl_gilo"]), pctl_shum=float(d["pctl_shum"]),
                             call=d["call"]))
    return rows


# ------------------------------------------------------------------ Fig 8 (organ contrast)
def fig8_panel_genefst(ax, genes, bg, call_of):
    """Panel a: gene-level F_ST vs background, bars recoloured by the percentile classification."""
    from matplotlib.patches import Patch
    g = [r for r in genes if r["n_snp"] > 0]
    g.sort(key=lambda r: r["gene_fst_gs"])
    names = [r["gene"] for r in g]
    vals = [r["gene_fst_gs"] for r in g]
    y = np.arange(len(g))
    med = float(np.median(bg)); p95 = float(np.percentile(bg, 95))
    ax.axvspan(0, p95, color="#b9c4d0", alpha=0.35, zorder=0,
               label="genome background (0-95th pct)")
    ax.axvline(med, color="#5a6b7b", ls="--", lw=0.8, zorder=1,
               label=f"background median {med:.3f}")
    cols = [CALL_COL[call_of.get(r["gene"], "baseline-level")] for r in g]
    ax.barh(y, vals, color=cols, edgecolor="black", lw=0.4, zorder=2)
    for yi, r in zip(y, g):
        ax.text(r["gene_fst_gs"] + 0.006, yi, f"p={r['emp_p']:.3f}", va="center", fontsize=6)
    ax.set_yticks(y); ax.set_yticklabels(names)
    ax.set_xlabel(r"gene-level $F_{ST}$ (Gilo vs Shum)")
    ax.set_xlim(0, max(vals) * 1.25)
    hleg = [Patch(facecolor=CALL_COL["fruit"], label="fruit-elevated"),
            Patch(facecolor=CALL_COL["leaf"], label="leaf-elevated"),
            Patch(facecolor=CALL_COL["baseline-level"], label="background")]
    ax.legend(handles=hleg, loc="lower right", frameon=False, fontsize=6)


def fig8_panel_scatter(ax, loci):
    """Panel b: each locus's PBS percentile vs its own branch background. Gilo (x) vs Shum (y)."""
    pts = [(r["pctl_gilo"], r["pctl_shum"]) for r in loci]
    # greedy label placement: nudge each label off its marker, pushing apart collisions
    lx = [x for x, _ in pts]; ly = [y + 0.035 for _, y in pts]
    for _ in range(400):
        moved = False
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                dx = lx[i] - lx[j]; dy = ly[i] - ly[j]
                if abs(dx) < 0.15 and abs(dy) < 0.05:
                    push = 0.018 if dx >= 0 else -0.018
                    lx[i] += push; lx[j] -= push
                    ly[i] += 0.009 if dy >= 0 else -0.009
                    ly[j] -= 0.009 if dy >= 0 else -0.009
                    moved = True
        if not moved:
            break
    for r, (mx, my), tx, ty in zip(loci, pts, lx, ly):
        c = CALL_COL[r["call"]]
        ax.scatter(mx, my, s=26, color=c, edgecolor="black", linewidth=0.4, zorder=3)
        ty = min(max(ty, 0.02), 0.99); tx = min(max(tx, 0.02), 0.99)
        if abs(tx - mx) > 0.01 or abs(ty - my) > 0.04:
            ax.plot([mx, tx], [my, ty], color=c, lw=0.4, alpha=0.6, zorder=2)
        ax.annotate(r["gene"], (tx, ty), fontsize=6, color=c, zorder=4,
                    ha="center", va="center")
    ax.axvline(ELEV, color="0.4", ls=":", lw=0.9, zorder=1)
    ax.axhline(ELEV, color="0.4", ls=":", lw=0.9, zorder=1)
    # 90th-percentile guide labels in clear interior areas, away from the plotted loci
    ax.text(ELEV + 0.012, 0.42, "90th pct", fontsize=5, color="0.4", ha="left", va="center", rotation=90)
    ax.text(0.40, ELEV + 0.012, "90th pct", fontsize=5, color="0.4", ha="center", va="bottom")
    ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel(r"PBS$_{Gilo}$ percentile (fruit branch)")
    ax.set_ylabel(r"PBS$_{Shum}$ percentile (leaf branch)")


def fig8_panel_freqtraj(ax, snps, call_of):
    """Panel e: wild->organ frequency shift for the two exemplars, coloured by classification."""
    picks = [("SGT2", "fruit", "SGT2 (fruit-elevated)"),
             ("GAME11", "leaf", "GAME11 (leaf-elevated)")]
    xlab = ["wild\n(anguivi)", "Gilo\n(fruit)", "Shum\n(leaf)"]
    for gene, cls, tag in picks:
        arr = snps.get(gene)
        if arr is None:
            continue
        col = CALL_COL["fruit" if cls == "fruit" else "leaf"]
        d = arr[:, 4]; sel = d >= np.percentile(d, 75)
        pa = arr[sel, 3]; pg = arr[sel, 1]; ps = arr[sel, 2]
        for k in range(int(sel.sum())):
            ax.plot([0, 1, 2], [pa[k], pg[k], ps[k]], color=col, alpha=0.18, lw=0.7)
        ax.plot([0, 1, 2], [np.mean(pa), np.mean(pg), np.mean(ps)], color=col, lw=2.2,
                marker="o", label=tag)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(xlab)
    ax.set_ylabel(r"alt-allele frequency (top-quartile $\delta$ SNPs)")
    ax.set_ylim(-0.02, 1.02)
    ax.legend(loc="upper right", frameon=False)


def fig8_panel_null(ax, genes, bg, call_of):
    """Panel f: gene F_ST vs background null, loci coloured by the percentile classification."""
    from matplotlib.patches import Patch
    ax.hist(bg, bins=40, color="#b9c4d0", edgecolor="white", lw=0.3)
    g = [r for r in genes if r["n_snp"] > 0]
    for r in g:
        ax.axvline(r["gene_fst_gs"], color=CALL_COL[call_of.get(r["gene"], "baseline-level")],
                   lw=1.0, alpha=0.85)
    top = max(g, key=lambda r: r["gene_fst_gs"])    # SGT2, far right
    ax.axvline(top["gene_fst_gs"], color=CALL_COL[call_of.get(top["gene"], "baseline-level")], lw=1.6)
    # label to the LEFT of the far-right vline and mid-height, clear of the upper-right key
    ax.text(top["gene_fst_gs"] - 0.01, ax.get_ylim()[1] * 0.55, top["gene"],
            fontsize=6, ha="right", va="center")
    ax.set_xlabel(r"gene-level ratio-of-sums $F_{ST}$")
    ax.set_ylabel("background windows")
    handles = [Patch(color=CALL_COL["fruit"], label="fruit-elevated"),
               Patch(color=CALL_COL["leaf"], label="leaf-elevated"),
               Patch(color=CALL_COL["baseline-level"], label="background")]
    ax.legend(handles=handles, loc="upper right", frameon=False)


def build_fig8():
    m = _import(ROOT / "scripts/41_organ_contrast_figures.py", "organ41")
    genes = m.load_genes(); snps = m.load_snps(); bg = np.load(m.BGNPY)
    loci = load_pbs_loci()
    call_of = {r["gene"]: r["call"] for r in loci}
    # three rows of two panels, built at the final printed size (7 x 9 in)
    fig, axes = plt.subplots(3, 2, figsize=(7.0, 9.0))
    fig8_panel_genefst(axes[0, 0], genes, bg, call_of)   # a (recoloured)
    fig8_panel_scatter(axes[0, 1], loci)                 # b (new percentile scatter)
    m.panel_delta(axes[1, 0], snps, genes)               # c
    m.panel_chr7(axes[1, 1], snps, genes)                # d
    axes[1, 1].legend(loc="upper center", frameon=False)  # move key off the GAME2 label
    fig8_panel_freqtraj(axes[2, 0], snps, call_of)       # e (recoloured by classification)
    fig8_panel_null(axes[2, 1], genes, bg, call_of)      # f (recoloured by classification)
    for ax, L in zip(axes.flat, "abcdef"):               # row-major -> a,b,c,d,e,f
        panel_label(ax, L, x=-0.11)
    fig.tight_layout(h_pad=1.8, w_pad=2.2)
    g3_save(fig, "Fig8_organ_contrast")
    plt.close(fig)
    print("wrote Fig8_organ_contrast")


# ------------------------------------------------------------------ Fig S11 (PBS background)
def build_figS11():
    d = np.load(NPZ)
    pg = d["pbs_gilo_win"]; ps = d["pbs_shum_win"]
    ok = np.isfinite(pg) & np.isfinite(ps)
    base_g, base_s = pg[ok], ps[ok]
    loci = load_pbs_loci()
    stat = {}
    for nm, a in (("gilo", base_g), ("shum", base_s)):
        stat[nm] = dict(med=np.median(a), mean=np.mean(a), p90=np.percentile(a, 100 * ELEV))
    bins = np.linspace(-0.1, 0.6, 46)

    # built at the final printed size (7 in wide): two baseline histograms on top,
    # the raw per-locus PBS bars spanning the bottom row
    fig = plt.figure(figsize=(7.0, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05])
    axA = fig.add_subplot(gs[0, 0]); axB = fig.add_subplot(gs[0, 1]); axC = fig.add_subplot(gs[1, :])

    def hist_panel(ax, base, loci_vals, s, xlab):
        ax.hist(base, bins=bins, color="0.80", edgecolor="0.6", linewidth=0.3, density=True, zorder=1)
        ax.axvline(s["med"], color="0.35", lw=0.8, ls="--", zorder=2)
        ax.axvline(s["mean"], color="0.55", lw=0.8, ls="-", zorder=2)
        ax.axvline(s["p90"], color="0.35", lw=0.8, ls=":", zorder=2)
        ymax = ax.get_ylim()[1]
        # median/mean are close in x: offset their labels to opposite sides so they don't collide
        ax.text(s["med"], ymax * 1.00, "median", fontsize=5, color="0.35", ha="right", va="top")
        ax.text(s["mean"], ymax * 1.00, "mean", fontsize=5, color="0.55", ha="left", va="top")
        ax.text(s["p90"], ymax * 0.88, "p90", fontsize=5, color="0.35", ha="center", va="top")
        # one distinct height per locus (sorted by value) -> a monotone staircase, labels never collide
        order = np.argsort([v for v, _, _ in loci_vals])
        levels = np.linspace(ymax * 0.10, ymax * 0.78, len(loci_vals))
        for rank, i in enumerate(order):
            v, gene, call = loci_vals[i]
            yv = levels[rank]
            ax.plot([v, v], [0, yv], color=CALL_COL[call], lw=0.7, zorder=3)
            ax.scatter([v], [yv], color=CALL_COL[call], s=14, zorder=4, edgecolor="white", linewidth=0.3)
            ax.annotate(gene, (v, yv), xytext=(2, 1), textcoords="offset points",
                        fontsize=5, color=CALL_COL[call], va="bottom", ha="left")
        ax.set_xlabel(xlab); ax.set_ylabel("genome-wide baseline density")

    loci_g = [(r["pbs_gilo"], r["gene"], r["call"]) for r in loci]
    loci_s = [(r["pbs_shum"], r["gene"], r["call"]) for r in loci]
    hist_panel(axA, base_g, loci_g, stat["gilo"], r"PBS$_{Gilo}$ (fruit branch)")
    hist_panel(axB, base_s, loci_s, stat["shum"], r"PBS$_{Shum}$ (leaf branch)")

    # panel c: raw PBS bars per locus for both branches (the bars previously in Fig 8b)
    g = sorted(loci, key=lambda r: r["pbs_gilo"] - r["pbs_shum"])
    yy = np.arange(len(g))
    axC.barh(yy + 0.2, [r["pbs_gilo"] for r in g], height=0.4, color="#D55E00",
             edgecolor="black", lw=0.4, label="Gilo branch (fruit)")
    axC.barh(yy - 0.2, [r["pbs_shum"] for r in g], height=0.4, color="#0072B2",
             edgecolor="black", lw=0.4, label="Shum branch (leaf)")
    axC.axvline(0, color="black", lw=0.6)
    axC.set_yticks(yy); axC.set_yticklabels([r["gene"] for r in g])
    axC.set_xlabel("population branch statistic (PBS) vs wild anguivi")
    axC.legend(loc="lower right", frameon=False, fontsize=6)

    for ax, L in zip((axA, axB, axC), "abc"):
        panel_label(ax, L)
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=CALL_COL[k], markersize=5, label=lab)
               for k, lab in [("fruit", "fruit (Gilo elevated)"), ("leaf", "leaf (Shum elevated)"),
                              ("baseline-level", "baseline-level")]]
    # legend above the plot area in one row, so it covers neither "p90" nor a locus label (2026-12-23)
    axA.legend(handles=handles, fontsize=5, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3,
               frameon=False, handletextpad=0.2, columnspacing=1.0, borderaxespad=0.2)
    fig.tight_layout()
    g3_save(fig, "FigS11_PBS_background")
    plt.close(fig)
    print("wrote FigS11_PBS_background")


# --------------------------------------- figures rebuilt by running their own plotting script
# Each script builds its figure exactly as it normally does; we run it with the unified font
# applied and capture its main figure, re-saving that same figure to figures_G3/ at 600 dpi.
# (script path relative to scripts/, the script's own main-figure output stem, the G3 name)
SCRIPT_FIGS = {
    "fig2":  ("06_species_tree.py", "Fig3_species_tree", "Fig2_species_tree"),
    "fig3":  ("45_sga_chemistry_figure.py", "Fig_P1_mechanism_C_chemistry", "Fig3_pathway_chemistry"),
    "fig4":  ("09_game_inventory.py", "Fig4_game_inventory", "Fig4_inventory"),
    "fig5":  ("13_sgt1_array_figure.py", "Fig6_SGT1_tandem_array", "Fig5_SGT1_locus"),
    "fig6":  ("66_fig8_resolving_game4.py", "Fig8_resolving_game4", "Fig6_resolving_GAME4"),
    "fig7":  ("26_game_selection_figure.py", "Fig10_game_selection_summary", "Fig7_selection_tests"),
    "fig9":  ("phase1b_pangenome/pg_fig9_label_audit.py", "Fig9_label_audit", "Fig9_genome_wide_audit"),
    "figS10": ("47_game_phylocorrect_figure.py", "Fig_P1_game_copynumber_phylo", "FigS10_copynumber_on_tree"),  # 2026-12-23
    "figS13": ("55_gilo_rnaseq_tissue_atlas.py", "Fig_P1_gilo_tissue_expression", "FigS13_gilo_tissue_expression"),  # GAME18 removed 2026-12-23
    "figS8": ("27_game_copynumber_figure.py", "Fig11_game_copynumber", "FigS8_copy_number"),  # nine genes, 2026-12-23
}


_FONT_KEYS = {"font.family", "font.serif", "font.sans-serif", "font.monospace",
              "font.cursive", "font.fantasy", "mathtext.fontset", "mathtext.rm",
              "mathtext.it", "mathtext.bf", "mathtext.sf"}


def install_font_lock():
    """Pin the unified font so scripts cannot override it while building their figures.

    matplotlib Text captures its font at creation time, so re-applying the style after a
    figure is built does nothing; the font must be fixed for the whole build. g3_style()
    is applied first, then every attempt to change a font-family rcParam (via update, []=,
    or style.use) is ignored for the global rcParams.
    """
    import matplotlib as mpl
    g3_style()
    rp = mpl.rcParams
    RcParams = type(rp)
    real_update = rp.update
    real_setitem = RcParams.__setitem__

    def filtered_update(d=None, **kw):
        d = {k: v for k, v in dict(d or {}).items() if k not in _FONT_KEYS}
        kw = {k: v for k, v in kw.items() if k not in _FONT_KEYS}
        return real_update(d, **kw)

    def filtered_setitem(self, k, v):
        if self is rp and k in _FONT_KEYS:
            return
        return real_setitem(self, k, v)

    rp.update = filtered_update
    RcParams.__setitem__ = filtered_setitem


def run_script_to_g3(script_rel, target_stem, g3_name):
    import matplotlib.figure as mfig
    path = ROOT / "scripts" / script_rel
    done = {}
    orig = mfig.Figure.savefig

    def patched(self, fname, *a, **k):
        r = orig(self, fname, *a, **k)
        try:
            stem = Path(str(fname)).stem
        except Exception:
            stem = None
        if stem == target_stem and "d" not in done:
            done["d"] = True
            g3_save(self, g3_name)   # font is already locked to the unified family
        return r

    mfig.Figure.savefig = patched
    try:
        g = {"__name__": "__main__", "__file__": str(path)}
        exec(compile(path.read_text(), str(path), "exec"), g)
    finally:
        mfig.Figure.savefig = orig
    if "d" not in done:
        raise RuntimeError(f"{target_stem} was never saved by {script_rel}")
    print(f"wrote {g3_name}  (from {script_rel})")


def build_fig1():
    """Fig 1: RIdeogram chromosome maps (a-d) + JCVI S. aethiopicum-tomato synteny (e).
    Built by scripts/fig1_rideogram.R (RIdeogram 0.2.2) and scripts/fig1_assemble.py (jcvi 1.2.7, env `jcvi`),
    which writes figures_G3/Fig1_chromosome_maps.{tif,pdf} directly (Arial, 600 dpi)."""
    import subprocess
    subprocess.run(["Rscript", str(ROOT / "scripts/fig1_rideogram.R")], check=True)
    subprocess.run(["python", str(ROOT / "scripts/fig1_assemble.py")], check=True)
    print("wrote Fig1_chromosome_maps (RIdeogram + JCVI)")


def _tsv_rows(path):
    """Rows of a results table as dicts, numeric fields converted to float (n_snp to int)."""
    out = []
    with open(path) as fh:
        rd = csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")
        for r in rd:
            d = {}
            for k, v in r.items():
                try:
                    d[k] = int(v) if k == "n_snp" else float(v)
                except (TypeError, ValueError):
                    d[k] = v
            out.append(d)
    return out


def _plot_from_table(script_rel, modname, table, target_stem, g3_name, call):
    """Run a script's own make_figure() on its saved table (no re-analysis) and export to figures_G3."""
    import matplotlib.figure as mfig
    mod = _import(ROOT / "scripts" / script_rel, modname)
    rows = _tsv_rows(ROOT / table)
    done = {}
    orig = mfig.Figure.savefig

    def patched(self, fname, *a, **k):
        r = orig(self, fname, *a, **k)
        if Path(str(fname)).stem == target_stem and "d" not in done:
            done["d"] = True
            g3_save(self, g3_name)
        return r

    mfig.Figure.savefig = patched
    try:
        call(mod, rows)
    finally:
        mfig.Figure.savefig = orig
    if "d" not in done:
        raise RuntimeError(f"{target_stem} was never saved by {script_rel}")
    print(f"wrote {g3_name}  (from {script_rel}, plotted from {table})")


def build_figS3():
    """Supplemental Figure S3: PBS bootstrap, nine loci (Table_P1_organ_contrast_bootstrap.tsv)."""
    _plot_from_table("51_organ_contrast_bootstrap.py", "m51", "results/tables/Table_P1_organ_contrast_bootstrap.tsv",
                     "Fig_P1_organ_contrast_bootstrap", "FigS3_PBS_bootstrap", lambda m, rows: m.make_figure(rows))


def build_figS5():
    """Supplemental Figure S5: SNP-count-matched null, nine loci (Table_P1_organ_contrast_matchednull.tsv)."""
    _plot_from_table("53_organ_contrast_matched_nulls.py", "m53", "results/tables/Table_P1_organ_contrast_matchednull.tsv",
                     "Fig_P1_matched_nulls", "FigS5_matched_null", lambda m, rows: m.make_figure(rows, None))


def build_figS1():
    """Supplemental Figure S1: nine family gene trees, panels a-i (ggtree; scripts/figS1_gene_trees.R)."""
    import subprocess
    subprocess.run(["Rscript", str(ROOT / "scripts/figS1_gene_trees.R")], check=True)
    print("wrote FigS1_gene_trees (ggtree)")


BUILDERS = {"fig1": build_fig1, "fig8": build_fig8, "figS11": build_figS11,
            "figS1": build_figS1, "figS3": build_figS3, "figS5": build_figS5}
for _k, (_s, _stem, _name) in SCRIPT_FIGS.items():
    BUILDERS[_k] = (lambda s, st, n: (lambda: run_script_to_g3(s, st, n)))(_s, _stem, _name)

if __name__ == "__main__":
    install_font_lock()   # g3_style() + pin the font for the whole build
    want = [a for a in sys.argv[1:]] or list(BUILDERS)
    for name in want:
        print(f"--- {name} ---")
        BUILDERS[name]()
