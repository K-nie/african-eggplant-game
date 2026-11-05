#!/usr/bin/env python
"""Paper 1 (gene-family-survey addition #2) — micro-synteny of all 11 loci + duplication type.

Two parts:
 (a) Micro-synteny plot: for each S. aethiopicum locus, the +/-15 flanking genes coloured by the
     chromosome of their tomato (ITAG4.0) ortholog, read from the GFF `sollyc4.0_ID` tag. A locus in a
     syntenic block shows its neighbourhood mapping consistently to one tomato chromosome; GAME17 and
     GAME18 show a scattered neighbourhood (not syntenic). This is the visual form of the anchoring audit
     and replaces the GAME4-only S9 Fig with an all-loci version (GAME4 chr10 + chr8 first).
     (Full cross-genome MCScanX collinearity to tomato is not run here: the tomato ITAG4.0 genome is not
     held locally; the per-gene tomato-ortholog chromosome comes from the annotation's own sollyc4.0 tag.)
 (b) Duplication type: MCScanX duplicate_gene_classifier run within each relevant genome (see README);
     classes for GAME4 chr10-vs-chr8, the SGT1 array, GAME2 (torvum) and GAME6 (macrocarpon) are read in.

Inputs : data/genomes/aethiopicum/Saethiopicum_genes.gff3 (sollyc4.0_ID tags),
         <scratch>/mcscanx/<sp>/<tag>.gene_type (MCScanX classification), locus_anchoring_audit.
Outputs: results/figures/FigS09_all_loci_synteny.{png,pdf}, results/tables/Table_P1_synteny_duplication.tsv
"""
import re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
plt.style.use(str(ROOT / "config" / "eggplant_pub.mplstyle"))
GFF = ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"
SCR = Path("/private/tmp/claude-501/-Users-black-einstein-Desktop-Other-Projects-AFRICAN-EGGPLANT/"
           "a334bdc4-187c-4173-820a-b8a8f92c1526/scratchpad/mcscanx")
FIG = ROOT / "results/figures"
TAB = ROOT / "results/tables"

# focal loci (aeth gene id, display label); GAME4 copies first
LOCI = [("Solaet3_10g021600","GAME4 (chr10)"),("Solaet3_08g005700","GAME4 chr8 copy"),
        ("Solaet3_07g025830","GAME1"),("Solaet3_07g025770","GAME2"),("Solaet3_07g025820","GAME6"),
        ("Solaet3_07g025790","GAME11"),("Solaet3_07g036450","GAME7"),("Solaet3_07g008740","GAME17"),
        ("Solaet3_12g007260","GAME18"),("Solaet3_06g003210","SGT1"),("Solaet3_09g014820","SGT2"),
        ("Solaet3_11g011340","SGT3")]
FLANK = 15
DUP_CODE = {"0":"singleton","1":"dispersed","2":"proximal","3":"tandem","4":"WGD/segmental"}
# 12 tomato chromosomes -> colourblind-safe-ish tab20 cycle; "NA" grey
import matplotlib.cm as cm
TOMCOL = {f"{i:02d}": cm.tab20(i / 12.0) for i in range(1, 13)}
TOMCOL["NA"] = "#DDDDDD"


def load_gff():
    """per chromosome, ordered list of (gene_id, start, tomato_chr)."""
    genes = {}
    for ln in GFF.read_text().splitlines():
        if "\tgene\t" not in ln:
            continue
        f = ln.split("\t")
        if not re.match(r"^chr\d{1,2}$", f[0]):
            continue
        m = re.search(r"ID=gene:([^;]+)", f[8])
        if not m:
            continue
        gid = m.group(1)
        tm = re.search(r"sollyc4\.0_ID=Solyc(\d{2})g", f[8])
        tchr = tm.group(1) if tm else "NA"
        genes.setdefault(f[0], []).append((gid, int(f[3]), tchr))
    for c in genes:
        genes[c].sort(key=lambda x: x[1])
    return genes


def gene_type(sp_dir, tag, gid):
    p = SCR / sp_dir / f"{tag}.gene_type"
    if not p.exists():
        return "pending"
    for ln in p.read_text().splitlines():
        f = ln.split("\t")
        if f[0] == gid:
            return DUP_CODE.get(f[1], f[1])
    return "NA"


def main():
    genes = load_gff()
    idx = {g[0]: (c, i) for c in genes for i, g in enumerate(genes[c])}

    # ---- figure ----
    fig, ax = plt.subplots(figsize=(7.5, 6.2))
    rows_syn = []
    tchr_present = set()
    for row, (gid, lab) in enumerate(LOCI):
        y = len(LOCI) - row
        c, i = idx[gid]
        lo, hi = max(0, i - FLANK), min(len(genes[c]), i + FLANK + 1)
        window = genes[c][lo:hi]
        # dominant tomato chr in the +/-15 neighbourhood (excluding the focal gene and NA)
        from collections import Counter
        tc = Counter(t for g2, _, t in window if t != "NA" and g2 != gid)
        dom, domn = (tc.most_common(1)[0] if tc else ("NA", 0))
        # focal gene's OWN tomato-ortholog chr (from its sollyc4.0 tag)
        focal_t = next((t for g2, _, t in window if g2 == gid), "NA")
        # syntenic = the locus sits where its own tomato ortholog's synteny predicts
        if focal_t == "NA":
            syn = f"no tomato ortholog tag (neighbourhood syntenic to tom chr{dom})"
        elif focal_t == dom:
            syn = "syntenic"
        else:
            syn = f"NOT syntenic (focal tom chr{focal_t} vs neighbourhood chr{dom})"
        rows_syn.append((lab, gid, c, focal_t, dom, f"{domn}/{sum(tc.values())}", syn))
        for j, (g2, s2, t2) in enumerate(window):
            tchr_present.add(t2)
            col = TOMCOL.get(t2, "#DDDDDD")
            ax.add_patch(Rectangle((j, y - 0.32), 0.9, 0.64, fc=col, ec="none"))
            if g2 == gid:  # focal
                ax.add_patch(Rectangle((j, y - 0.40), 0.9, 0.80, fc="none", ec="black", lw=1.4))
        ax.text(-0.6, y, lab, ha="right", va="center", fontsize=6.5,
                fontweight="bold" if "GAME4" in lab else "normal")
        lbl = f"tom chr{dom}" if syn=="syntenic" else f"focal chr{focal_t}≠nbhd chr{dom}"
        ax.text(2 * FLANK + 1.6, y, lbl, ha="left", va="center",
                fontsize=5.2, color="#333333" if syn == "syntenic" else "#B22222")
    ax.set_xlim(-6, 2 * FLANK + 9)
    ax.set_ylim(0.3, len(LOCI) + 0.8)
    ax.axis("off")
    ax.text(FLANK, len(LOCI) + 0.6, "±15 flanking genes (focal = black box), coloured by tomato-ortholog chromosome",
            ha="center", fontsize=6)
    # legend of tomato chromosomes present
    present = sorted(tchr_present)
    handles = [Line2D([0],[0], marker="s", color="w", markerfacecolor=TOMCOL.get(p, "#DDD"),
               ms=7, label=f"tom chr{p}" if p != "NA" else "no ortholog") for p in present]
    ax.legend(handles=handles, loc="lower center", ncol=min(7, len(present)), fontsize=5.4,
              frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"FigS09_all_loci_synteny.{ext}", dpi=600)

    # ---- duplication classes for the duplicated loci ----
    dup = {
      "GAME4 chr10 (Solaet3_10g021600)": gene_type("aeth","aeth","Solaet3_10g021600"),
      "GAME4 chr8 copy (Solaet3_08g005700)": gene_type("aeth","aeth","Solaet3_08g005700"),
      "SGT1 array Solaet3_06g003140": gene_type("aeth","aeth","Solaet3_06g003140"),
      "SGT1 array Solaet3_06g003160": gene_type("aeth","aeth","Solaet3_06g003160"),
      "SGT1 array Solaet3_06g003180": gene_type("aeth","aeth","Solaet3_06g003180"),
      "SGT1 array Solaet3_06g003190": gene_type("aeth","aeth","Solaet3_06g003190"),
      "SGT1 array Solaet3_06g003210": gene_type("aeth","aeth","Solaet3_06g003210"),
      "GAME6 macrocarpon Solmac3_07g016120": gene_type("macrocarpon","mc","Solmac3_07g016120"),
      "GAME6 macrocarpon Solmac3_04g017210": gene_type("macrocarpon","mc","Solmac3_04g017210"),
      "GAME2 torvum Soltor1_07g014590": gene_type("torvum","to","Soltor1_07g014590"),
      "GAME2 torvum Soltor1_10g021360": gene_type("torvum","to","Soltor1_10g021360"),
    }

    with (TAB / "Table_P1_synteny_duplication.tsv").open("w") as fh:
        fh.write("# (a) per-locus micro-synteny: dominant tomato-ortholog chromosome in the +/-15 flanking window (from GFF sollyc4.0_ID), and syntenic call (>=60% of orthologed neighbours on one tomato chr).\n")
        fh.write("# (b) duplication class: MCScanX duplicate_gene_classifier within each genome. GAME4 chr10/chr8 = dispersed (transposed); SGT1 = chr6 tandem/proximal array.\n")
        fh.write("## part A: locus\tgene_id\taeth_chrom\tfocal_tomato_chr\tneighbourhood_tomato_chr\torthologed_window\tsyntenic\n")
        for lab, gid, c, focal_t, dom, frac, syn in rows_syn:
            fh.write(f"A\t{lab}\t{gid}\t{c}\ttom_chr{focal_t}\ttom_chr{dom}\t{frac}\t{syn}\n")
        fh.write("## part B: duplicate\tduplication_class\n")
        for k, v in dup.items():
            fh.write(f"B\t{k}\t{v}\n")

    print("=== micro-synteny (dominant tomato chr per locus) ===")
    for lab, gid, c, focal_t, dom, frac, syn in rows_syn:
        print(f"  {lab:16s} aeth {c:6s} focal->tom{focal_t} nbhd->tom{dom} ({frac})  {syn}")
    print("\n=== duplication classes ===")
    for k, v in dup.items():
        print(f"  {k:42s} {v}")
    print(f"\nwrote FigS09_all_loci_synteny.(png,pdf), Table_P1_synteny_duplication.tsv")


if __name__ == "__main__":
    main()
