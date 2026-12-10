#!/usr/bin/env python3
"""GAME4 paralog residue comparison -- step 6: figure FigS_GAME4_paralog_residues.

(a) MAFFT alignment restricted to the active-site pocket residues (<=5 A of heme) and the
    three conserved P450 motif blocks (heme / K-helix / I-helix); residues differing from
    tomato GAME4 are shaded. (b) tomato GAME4 AlphaFold model with heme (from 6A15
    superposition) and the pocket positions where the chr8 silent copy differs (137, 434)
    highlighted (rendered separately in PyMOL -> _work/panelB.png).

Lowercase bold panel letters, Arial, no in-plot titles/text/arrows (panel letters only).
Outputs 600-dpi TIFF + vector PDF, <=7 in wide.
"""
import os
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib import font_manager
from matplotlib.patches import Rectangle

# Arial
for fp in ["/System/Library/Fonts/Supplemental/Arial.ttf"]:
    if os.path.exists(fp): font_manager.fontManager.addfont(fp)
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42   # editable text in PDF

OUT = "results/game4_paralogs"
TOM = "SlGAME4_Solyc12g006460"

def read_fasta(p):
    d, n, s = {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if n: d[n] = "".join(s)
            n = line[1:].split()[0]; s = []
        else: s.append(line.strip())
    if n: d[n] = "".join(s)
    return d

aln = read_fasta(f"{OUT}/game4_set.aln.faa")
col_of = [c for c, ch in enumerate(aln[TOM]) if ch != "-"]  # GAME4 ungapped idx(0-based)->col
col_to_resnum = {c: i + 1 for i, c in enumerate(col_of)}     # alignment col -> GAME4 resnum(1-based)

# motif column blocks (GAME4 0-based residue spans)
# heme FSMGPKSCPG (Cys = resnum 435); K-helix ExxR = ETLR (E at 0-based 357); I-helix AGFE region
HEME = range(427, 437); KH = range(357, 361); IH = range(293, 303)
heme_cols = [col_of[i] for i in HEME]
kh_cols   = [col_of[i] for i in KH]
ih_cols   = [col_of[i] for i in IH]
pocket_cols = [int(l.split("\t")[3]) for l in open(f"{OUT}/pocket_residues.tsv") if l[:1].isdigit()]

# classify columns: heme > K-helix > I-helix > pocket-only
cat = {}
for c in pocket_cols: cat[c] = "pocket"
for c in ih_cols: cat[c] = "ihelix"
for c in kh_cols: cat[c] = "khelix"
for c in heme_cols: cat[c] = "heme"
# four ordered blocks; pocket block = pocket residues NOT already in a motif block
blocks = [sorted(set(heme_cols)),
          sorted(set(kh_cols)),
          sorted(set(ih_cols)),
          sorted(c for c in set(pocket_cols) if cat[c] == "pocket")]
# flatten to an x-layout with one blank slot between blocks (None = blank column)
layout = []
for bi, blk in enumerate(blocks):
    layout.extend(blk)
    if bi < len(blocks) - 1:
        layout.append(None)
cols = [c for c in layout if c is not None]

rows = [TOM,
        "Saet_chr10_Solaet3_10g021600", "Sang_chr10_Solang8_10g021550", "Smac_chr10_Solmac3_10g020950",
        "Saet_chr8_Solaet3_08g005700",  "Sang_chr8_Solang8_08g006260",  "Smac_chr8_Solmac3_08g005930",
        "StGAME4_XP006351981", "Sl_chr8CYP_Solyc08g007050"]
rowlab = {TOM: "Sl GAME4 (chr12)",
          "Saet_chr10_Solaet3_10g021600": "Sa chr10", "Sang_chr10_Solang8_10g021550": "San chr10",
          "Smac_chr10_Solmac3_10g020950": "Sm chr10", "Saet_chr8_Solaet3_08g005700": "Sa chr8",
          "Sang_chr8_Solang8_08g006260": "San chr8", "Smac_chr8_Solmac3_08g005930": "Sm chr8",
          "StGAME4_XP006351981": "St GAME4", "Sl_chr8CYP_Solyc08g007050": "Sl chr8 CYP"}
catcol = {"heme": "#d95f02", "khelix": "#1b9e77", "ihelix": "#7570b3", "pocket": "#bdbdbd"}

fig = plt.figure(figsize=(7.0, 5.6))
# panel a (top) and panel b (bottom)
axa = fig.add_axes([0.14, 0.60, 0.84, 0.34])
axb = fig.add_axes([0.03, 0.02, 0.94, 0.52])

nslot, nrow = len(layout), len(rows)   # nslot includes blank separator columns
axa.set_xlim(0, nslot); axa.set_ylim(0, nrow + 0.9); axa.invert_yaxis()
axa.axis("off")
for x, c in enumerate(layout):
    if c is None:
        continue                        # blank separator column
    # top classification strip
    axa.add_patch(Rectangle((x, -0.9), 1, 0.8, facecolor=catcol[cat[c]], edgecolor="white", lw=0.3))
    # cells
    for i, r in enumerate(rows):
        aa = aln[r][c]; ref = aln[TOM][c]
        diff = (aa != ref) and (r != TOM)
        fc = "#fdd0a2" if diff else "white"
        axa.add_patch(Rectangle((x, i), 1, 1, facecolor=fc, edgecolor="#e0e0e0", lw=0.3))
        axa.text(x + 0.5, i + 0.5, aa, ha="center", va="center",
                 fontsize=4.6, fontweight="bold" if diff else "normal",
                 color="#444444" if not diff else "#7f2704")
    # GAME4 residue number under EVERY column (pocket_residues.tsv numbering, 1-based)
    axa.text(x + 0.5, nrow + 0.15, str(col_to_resnum[c]), ha="center", va="top",
             fontsize=3.6, rotation=90)
for i, r in enumerate(rows):
    axa.text(-0.3, i + 0.5, rowlab[r], ha="right", va="center", fontsize=5.4)

# panel b image
img = mpimg.imread(f"{OUT}/_work/panelB.png")
axb.imshow(img); axb.axis("off")

# lowercase bold panel letters only
fig.text(0.015, 0.955, "a", fontsize=13, fontweight="bold")
fig.text(0.015, 0.545, "b", fontsize=13, fontweight="bold")

fig.savefig(f"{OUT}/FigS_GAME4_paralog_residues.tiff", dpi=600,
            pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(f"{OUT}/FigS_GAME4_paralog_residues.pdf", dpi=600)  # vector text/rects + embedded panel-b raster
print("wrote FigS_GAME4_paralog_residues.tiff / .pdf")
print(f"panel a: {nrow} seqs x {len(cols)} residue columns + {len(blocks)-1} blanks "
      f"(heme={len(blocks[0])} K={len(blocks[1])} I={len(blocks[2])} pocket-only={len(blocks[3])})")
