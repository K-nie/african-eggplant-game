#!/usr/bin/env python
"""Paper 1 (gene-family-survey addition #1) — chromosome map of the GAME/SGT pathway loci
across the four Solanum genomes.

Shows at a glance: the chr7 GAME cluster (GAME1/2/6/11 + GAME17 nearby), the chr6 SGT1 tandem
array, the chr10 GAME4 next to the silent chr8 copy, GAME17/GAME18 in their (non-syntenic)
positions, and the two lineage-specific duplicates (GAME2 extra in S. torvum chr10, GAME6 extra
in S. macrocarpon chr4). GAME genes vs UGT80 sterol GTs are drawn in different colours; the silent
chr8 GAME4 copy is an open marker.

Inputs : data/genomes/<sp>/<Sp>_genes.gff3 (gene coordinates), <Sp>.fasta.fai (chromosome lengths).
Tools  : Python + matplotlib (no TBtools); samtools faidx for the .fai.
Outputs: results/figures/Fig_P1_locus_map.{png,pdf}  (600 dpi, <=7.5 in wide, sans-serif)
         results/tables/Table_P1_locus_coordinates.tsv
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
GEN = ROOT / "data" / "genomes"
FIG = ROOT / "results" / "figures"
TAB = ROOT / "results" / "tables"

SP = [("aethiopicum", "Saethiopicum", "S. aethiopicum"),
      ("anguivi", "Sanguivi", "S. anguivi"),
      ("macrocarpon", "Smacrocarpon", "S. macrocarpon"),
      ("torvum", "Storvum", "S. torvum")]

C_GAME = "#0072B2"     # Okabe-Ito blue
C_STER = "#E69F00"     # Okabe-Ito orange

# (gene_id, family, class, kind)  kind: normal | chr8copy | arraydup | extradup
GENES = {
 "aethiopicum": [("Solaet3_07g025830","GAME1","GAME","normal"),("Solaet3_07g025770","GAME2","GAME","normal"),
   ("Solaet3_10g021600","GAME4","GAME","normal"),("Solaet3_08g005700","GAME4","GAME","chr8copy"),
   ("Solaet3_07g025820","GAME6","GAME","normal"),("Solaet3_07g036450","GAME7","GAME","normal"),
   ("Solaet3_07g025790","GAME11","GAME","normal"),("Solaet3_07g008740","GAME17","GAME","normal"),
   ("Solaet3_12g007260","GAME18","GAME","normal"),
   ("Solaet3_06g003140","SGT1","sterol","arraydup"),("Solaet3_06g003160","SGT1","sterol","arraydup"),
   ("Solaet3_06g003180","SGT1","sterol","arraydup"),("Solaet3_06g003190","SGT1","sterol","arraydup"),
   ("Solaet3_06g003210","SGT1","sterol","arraydup"),
   ("Solaet3_09g014820","SGT2","sterol","normal"),("Solaet3_11g011340","SGT3","sterol","normal")],
 "anguivi": [("Solang8_07g023950","GAME1","GAME","normal"),("Solang8_07g023880","GAME2","GAME","normal"),
   ("Solang8_10g021550","GAME4","GAME","normal"),("Solang8_08g006260","GAME4","GAME","chr8copy"),
   ("Solang8_07g023940","GAME6","GAME","normal"),("Solang8_07g033970","GAME7","GAME","normal"),
   ("Solang8_07g023890","GAME11","GAME","normal"),("Solang8_07g008430","GAME17","GAME","normal"),
   ("Solang8_12g006750","GAME18","GAME","normal"),
   ("Solang8_06g003170","SGT1","sterol","arraydup"),("Solang8_06g003190","SGT1","sterol","arraydup"),
   ("Solang8_06g003200","SGT1","sterol","arraydup"),("Solang8_06g003210","SGT1","sterol","arraydup"),
   ("Solang8_06g003230","SGT1","sterol","arraydup"),
   ("Solang8_09g015760","SGT2","sterol","normal"),("Solang8_11g011030","SGT3","sterol","normal")],
 "macrocarpon": [("Solmac3_07g016130","GAME1","GAME","normal"),("Solmac3_07g016090","GAME2","GAME","normal"),
   ("Solmac3_10g020950","GAME4","GAME","normal"),("Solmac3_08g005930","GAME4","GAME","chr8copy"),
   ("Solmac3_07g016120","GAME6","GAME","normal"),("Solmac3_04g017210","GAME6","GAME","extradup"),
   ("Solmac3_07g026310","GAME7","GAME","normal"),("Solmac3_07g016110","GAME11","GAME","normal"),
   ("Solmac3_12g006910","GAME18","GAME","normal"),
   ("Solmac3_06g002520","SGT1","sterol","normal"),("Solmac3_09g015590","SGT2","sterol","normal"),
   ("Solmac3_11g010490","SGT3","sterol","normal")],
 "torvum": [("Soltor1_07g014640","GAME1","GAME","normal"),("Soltor1_07g014590","GAME2","GAME","normal"),
   ("Soltor1_10g021360","GAME2","GAME","extradup"),("Soltor1_08g005850","GAME4","GAME","chr8copy"),
   ("Soltor1_07g014630","GAME6","GAME","normal"),("Soltor1_07g022970","GAME7","GAME","normal"),
   ("Soltor1_07g014620","GAME11","GAME","normal"),
   ("Soltor1_06g002360","SGT1","sterol","normal"),("Soltor1_09g015120","SGT2","sterol","normal"),
   ("Soltor1_11g011990","SGT3","sterol","normal")],
}
CHROMS = [f"chr{i}" for i in range(1, 13)]


def chrom_lengths(prefix):
    d = {}
    for ln in (GEN / prefix.split("/")[0] / f"{prefix.split('/')[-1]}.fasta.fai").read_text().splitlines():
        f = ln.split("\t")
        if f[0] in CHROMS:
            d[f[0]] = int(f[1])
    return d


def gene_coords(sp, prefix, ids):
    want = set(ids)
    coords = {}
    for ln in (GEN / sp / f"{prefix}_genes.gff3").read_text().splitlines():
        if "\tgene\t" not in ln:
            continue
        f = ln.split("\t")
        attr = f[8]
        gid = None
        for piece in attr.split(";"):
            if piece.startswith("ID=gene:"):
                gid = piece[len("ID=gene:"):]
            elif piece.startswith("Name=") and gid is None:
                gid = piece[5:]
        if gid in want:
            coords[gid] = (f[0], int(f[3]), int(f[4]))
    return coords


def main():
    fig, axes = plt.subplots(2, 2, figsize=(7.5, 6.8))
    axes = axes.ravel()
    rows = []
    MAXLEN = 0
    allcl = {}
    for sp, prefix, _ in SP:
        allcl[sp] = chrom_lengths(f"{sp}/{prefix}")
        MAXLEN = max(MAXLEN, max(allcl[sp].values()))

    for ax, (sp, prefix, disp) in zip(axes, SP):
        cl = allcl[sp]
        ids = [g[0] for g in GENES[sp]]
        coords = gene_coords(sp, prefix, ids)
        # draw chromosomes as vertical bars (x = chrom index, height = length)
        for xi, c in enumerate(CHROMS):
            L = cl.get(c, 0)
            ax.add_patch(plt.Rectangle((xi - 0.18, 0), 0.36, L / 1e6, fc="#EDEDED",
                                        ec="#BBBBBB", lw=0.5, zorder=1))
        # place gene markers
        for gid, fam, cls, kind in GENES[sp]:
            if gid not in coords:
                continue
            c, s, e = coords[gid]
            xi = CHROMS.index(c)
            mid = (s + e) / 2 / 1e6
            col = C_GAME if cls == "GAME" else C_STER
            if kind == "chr8copy":
                ax.plot(xi, mid, marker="o", ms=5.5, mfc="white", mec=col, mew=1.3, zorder=4)
            else:
                ax.plot(xi, mid, marker="o", ms=4.5, color=col, mec="white", mew=0.4, zorder=4)
            rows.append((sp, gid, fam, cls, kind, c, s, e))
        ax.set_xlim(-0.7, 11.7)
        ax.set_ylim(MAXLEN / 1e6 * 1.02, -3)   # inverted: chrom tops at top
        ax.set_xticks(range(12))
        ax.set_xticklabels([c.replace("chr", "") for c in CHROMS], fontsize=6)
        ax.set_yticks([0, 40, 80, 120])
        ax.tick_params(labelsize=6)
        ax.set_ylabel("position (Mb)", fontsize=7)
        ax.set_xlabel("chromosome", fontsize=7)
        ax.set_title(disp, fontsize=8, style="italic", loc="left")
        for sdir in ("right", "top"):
            ax.spines[sdir].set_visible(False)
        # annotate chr7 GAME cluster and chr6 SGT1 array (aeth/anguivi)
        if sp in ("aethiopicum", "anguivi"):
            ax.annotate("chr7 GAME cluster", xy=(6.05, 97), xytext=(8.3, 58),
                        fontsize=5.4, color=C_GAME, ha="left",
                        arrowprops=dict(arrowstyle="->", lw=0.6, color=C_GAME))
            ax.annotate("chr6 SGT1 array", xy=(5, 4), xytext=(1.0, 35),
                        fontsize=5.4, color=C_STER, ha="left",
                        arrowprops=dict(arrowstyle="->", lw=0.6, color=C_STER))
        # zoomed inset: the chr7 GAME1/2/6/11 cluster (too close to separate at genome scale)
        if sp == "aethiopicum":
            clus = [(gid, fam) for gid, fam, cls, kind in GENES[sp]
                    if coords.get(gid, ("", 0, 0))[0] == "chr7"
                    and 97.0e6 < (coords[gid][1]) < 98.2e6 and fam in ("GAME1","GAME2","GAME6","GAME11")]
            if clus:
                iax = ax.inset_axes([0.15, 0.07, 0.27, 0.26])
                kb0 = min(coords[g][1] for g, _ in clus) / 1e3 - 30
                kb1 = max(coords[g][2] for g, _ in clus) / 1e3 + 30
                iax.add_patch(plt.Rectangle((0, kb0), 1, kb1 - kb0, fc="#EDEDED", ec="#BBBBBB", lw=0.5))
                for gid, fam in sorted(clus, key=lambda z: coords[z[0]][1]):
                    mid = (coords[gid][1] + coords[gid][2]) / 2 / 1e3
                    iax.plot(0.5, mid, "o", ms=4, color=C_GAME, mec="white", mew=0.4)
                    iax.text(0.62, mid, fam, fontsize=4.6, va="center", ha="left", color=C_GAME)
                iax.set_xlim(0, 1.4); iax.set_ylim(kb1, kb0)
                iax.set_xticks([]); iax.tick_params(labelsize=4.5)
                iax.set_ylabel("chr7 (kb)", fontsize=4.8); iax.set_title("cluster zoom", fontsize=4.8)
                for s2 in ("right", "top", "bottom"):
                    iax.spines[s2].set_visible(False)

    # NOTE: species italic names are not figure titles but axis identifiers; no suptitle (global rule).
    handles = [Line2D([0],[0], marker="o", color="w", mfc=C_GAME, ms=7, label="GAME gene"),
               Line2D([0],[0], marker="o", color="w", mfc=C_STER, ms=7, label="sterol GT (UGT80)"),
               Line2D([0],[0], marker="o", color="w", mfc="white", mec="#333333", mew=1.3, ms=7,
                      label="silent chr8 GAME4 copy")]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=6.5, frameon=False,
               bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"Fig_P1_locus_map.{ext}", dpi=600)

    with open(TAB / "Table_P1_locus_coordinates.tsv", "w") as fh:
        fh.write("# GAME/SGT pathway locus coordinates used for Fig_P1_locus_map (gene midpoints).\n")
        fh.write("# kind: normal | chr8copy (silent transposed GAME4) | arraydup (SGT1 chr6 tandem array) | extradup (lineage-specific).\n")
        fh.write("species\tgene_id\tfamily\tclass\tkind\tchrom\tstart\tend\tmidpoint\n")
        for sp, gid, fam, cls, kind, c, s, e in rows:
            fh.write(f"{sp}\t{gid}\t{fam}\t{cls}\t{kind}\t{c}\t{s}\t{e}\t{(s+e)//2}\n")
    print(f"wrote Fig_P1_locus_map.(png,pdf) and Table_P1_locus_coordinates.tsv ({len(rows)} genes)")
    # quick per-species tally
    from collections import Counter
    for sp, _, _ in SP:
        n = sum(1 for r in rows if r[0] == sp)
        print(f"  {sp}: {n} loci plotted")


if __name__ == "__main__":
    main()
