#!/usr/bin/env python3
"""Fig 1 assembly (2026-12-08): RIdeogram panels a-d (scripts/fig1_rideogram.R) + JCVI panel e.

a-d  The RIdeogram SVGs of S. aethiopicum, S. anguivi, S. macrocarpon, S. torvum: chromosomes to scale, gene
     density in 1 Mb windows (gray), GAME blue circles, sterol glucosyltransferases orange squares, chromosome-8
     GAME4 copy vermilion triangle; loci within 1 Mb share one marker. Here each SVG loses RIdeogram's own legend,
     gains the text labels (chromosome-7 cluster, "SGT1 x5", extra GAME6 / GAME2 copies; white halo), is cropped to
     the chromosomes and rasterised at 600 dpi (RIdeogram::convertSVG).
e    JCVI karyotype (jcvi 1.2.7, used as a library) of S. aethiopicum vs tomato ITAG4.0 from the committed MCScanX
     run (docs/manuscript/tbtools_inputs/synteny/aeth_tomato.{gff,collinearity}): all collinear blocks in gray;
     anchor pairs whose S. aethiopicum gene lies within 15 genes of a pathway locus drawn in the locus colour.
Output: figures_G3/Fig1_chromosome_maps.{tif,pdf} (Arial, 600 dpi, 7.0 in wide), results/figures/Fig1_chromosome_maps.png.
Run with the jcvi env python: python scripts/fig1_assemble.py"""
import re, subprocess, pathlib, collections
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager as fm
ROOT = pathlib.Path(__file__).resolve().parents[1]
for f in ("/Library/Fonts/Arial.ttf", "/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
          "/System/Library/Fonts/Supplemental/Arial Italic.ttf"):
    if pathlib.Path(f).exists(): fm.fontManager.addfont(f)
mpl.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42, "text.usetex": False,
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image, ImageFont
ARIAL = "/Library/Fonts/Arial.ttf" if pathlib.Path("/Library/Fonts/Arial.ttf").exists() else "/System/Library/Fonts/Supplemental/Arial.ttf"
Image.MAX_IMAGE_PIXELS = None
D = ROOT / "results/figures/fig1_rideogram"; W = D / "jcvi"; W.mkdir(exist_ok=True)
SPS = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
COL = {"GAME": "#0072B2", "sterol": "#E69F00", "chr8": "#D55E00"}

# ---------------------------------------------------------------- a-d: edit the RIdeogram SVGs
LEGEND_TEXT = {"Low", "High", "sterol", "GAME", "chr8"}
def edit_svg(sp):
    s = (D / f"{sp}.svg").read_text()
    s = re.sub(r'<text [^>]*>(Low|High|sterol|GAME|chr8)</text>', "", s)
    s = re.sub(r'<rect x="[\d.]+" y="124(?:\.\d+)?" width="0\.0\d*" height="14\.17\d*"[^>]*/>', "", s)   # density legend bar
    s = re.sub(r'<rect [^>]*width="8" height="8"[^>]*/>', "", s)                                      # legend square
    s = re.sub(r'<circle [^>]*r="4" [^>]*/>', "", s)                                                   # legend circle
    s = re.sub(r'<path d="M566\.92912,195\.795271[^"]*"[^>]*/>', "", s)                               # legend triangle
    assert not any(f">{t}<" in s for t in LEGEND_TEXT)
    # chromosome columns from the number labels
    cols = {m.group(2): float(m.group(1)) for m in re.finditer(r'<text x="([\d.]+)" y="[\d.]+" [^>]*>(\d+)</text>', s)}
    marks = []
    for m in re.finditer(r'<circle cx="([\d.]+)" cy="([\d.]+)" r="4\.8\d*"', s): marks.append((float(m.group(1)), float(m.group(2))))
    for m in re.finditer(r'<rect x="([\d.]+)" y="([\d.]+)" width="9\.65\d*" height="9\.65\d*" style="fill:#E69F00', s):
        marks.append((float(m.group(1)) + 4.83, float(m.group(2)) + 4.83))
    for m in re.finditer(r'<path d="M([\d.]+),([\d.]+) L([\d.]+),[\d.]+ L([\d.]+),([\d.]+) Z" style="fill:#D55E00', s):
        marks.append(((float(m.group(1)) + float(m.group(3))) / 2, (float(m.group(2)) + float(m.group(5))) / 2))
    def chrom_of(x): return min(cols, key=lambda c: abs(cols[c] + 22 - x))   # markers sit ~22 units right of the label
    bychr = collections.defaultdict(list)
    for x, y in marks: bychr[chrom_of(x)].append((y, x))
    tab = [l.rstrip("\n").split("\t") for l in open(D / f"{sp}.markers.tsv")][1:]
    rows = collections.defaultdict(list)
    for r in tab: rows[r[0]].append(r)
    # ---- labels: every marker except the chromosome-8 GAME4 triangle; names from markers.tsv (locus table) ----
    FS = 17                                                    # same size as the chromosome numbers
    font = ImageFont.truetype(ARIAL, FS)
    def tbox(txt):                                             # (width, ascent, descent) in SVG units
        l, t, r, b = font.getbbox(txt, anchor="ls"); return r - l, -t, b
    # obstacles: chromosome bars (from the density segments), markers, chromosome numbers
    segs = collections.defaultdict(list)
    for m in re.finditer(r'<path d="M([\d.]+),([\d.]+) L([\d.]+),[\d.]+ L[\d.]+,([\d.]+) L', s):
        x0, y0, x1, y1 = map(float, m.groups())
        if x1 - x0 > 15: segs[round(x0, 1)].append((x0, x1, min(y0, y1), max(y0, y1)))
    bars = [(min(a for a, _, _, _ in v) - 2, min(t for _, _, t, _ in v) - 6, max(b for _, b, _, _ in v) + 2,
             max(d for _, _, _, d in v) + 6) for v in segs.values()]            # x0, y0, x1, y1 (rounded ends padded)
    obst = [(bx0, by0, bx1, by1) for bx0, by0, bx1, by1 in bars]
    obst += [(x - 6, y - 6, x + 6, y + 6) for x, y in marks]
    for c, cx in cols.items():
        w, a, d = tbox(c); obst.append((cx - 1, 635 - a - 1, cx + w + 1, 635 + d + 1))
    ytop = min(b[1] for b in bars) - 20
    XMIN, XMAX, YMIN, YMAX = 58.0, 730.0, ytop, 630.0
    def free(box):
        x0, y0, x1, y1 = box
        if x0 < XMIN or x1 > XMAX or y0 < YMIN or y1 > YMAX: return False
        return all(x1 <= o[0] or x0 >= o[2] or y1 <= o[1] or y0 >= o[3] for o in obst)
    def bar_of(mx):                                            # the bar left of a marker
        return max((b for b in bars if b[2] <= mx + 1), key=lambda b: b[2])
    labels = []; placed = []
    items = []
    for c, rs in rows.items():
        rs = sorted(rs, key=lambda r: int(r[1])); ms = sorted(bychr[c])
        assert len(rs) == len(ms), (sp, c, len(rs), len(ms))
        for r, (y, x) in zip(rs, ms):
            if r[3] == "chr8": continue                        # triangle: named by the legend key
            lab = r[8].replace(" (extra copy)", "") or ",".join(dict.fromkeys(r[6].split(",")))
            items.append((y, x, lab))
    for y, x, lab in sorted(items):
        w, a, d = tbox(lab); bx = bar_of(x)
        cands = []
        for dy in (0, -9, 9, -18, 18, -27, 27):
            base = y + (a - d) / 2 + dy
            cands.append(("h", x + 8, base, (x + 8, base - a, x + 8 + w, base + d)))                 # right of marker
            cands.append(("h", bx[0] - 3 - w, base, (bx[0] - 3 - w, base - a, bx[0] - 3, base + d)))  # left of its bar
        X = x + (a - d) / 2
        for gap in (8, 14):
            cands.append(("v", X, y - gap, (X - a, y - gap - w, X + d, y - gap)))                   # vertical, above
            cands.append(("v", X, y + gap + w, (X - a, y + gap, X + d, y + gap + w)))               # vertical, below
        choice = next((c_ for c_ in cands if free(c_[3])), None)
        assert choice is not None, f"{sp}: no free position for {lab} at y={y:.0f}"
        kind, tx, ty, box = choice; obst.append(box); placed.append((lab, kind))
        rot = f' transform="rotate(-90 {tx:.2f} {ty:.2f})"' if kind == "v" else ""
        labels.append(f'<text x="{tx:.2f}" y="{ty:.2f}" font-size="{FS}" font-family="Arial" fill="black"{rot}>{lab}</text>')
    print(sp, "labels:", placed)
    s = re.sub(r'(<text x="[\d.]+" y="[\d.]+") font-size="9"', r'\1 font-size="17"', s)   # chromosome numbers
    s = s.replace("</svg>", "\n".join(labels) + "\n</svg>")
    # crop: chromosomes + labels
    xs = [float(v) for v in re.findall(r'(?:x|cx)="([\d.]+)"', s)] + [float(v) for v in re.findall(r'M([\d.]+),', s)]
    ys = [float(v) for v in re.findall(r'(?:\by|cy)="([\d.]+)"', s)] + [float(v) for v in re.findall(r'M[\d.]+,([\d.]+)', s)]
    x0, x1, y0, y1 = 55, 735, min(y for y in ys if y > 100) - 8, max(ys) + 6
    s = re.sub(r'<svg id="svg" width="[\d.]+" height="[\d.]+"',
               f'<svg id="svg" width="{x1 - x0:.1f}" height="{y1 - y0:.1f}" viewBox="{x0} {y0:.1f} {x1 - x0:.1f} {y1 - y0:.1f}"', s, count=1)
    out = D / f"{sp}.panel.svg"; out.write_text(s)
    # convertSVG mishandles absolute paths; run it in the panel folder with relative names
    subprocess.run(["Rscript", "-e", f'suppressMessages(library(RIdeogram)); convertSVG("{sp}.panel.svg", device="png", dpi=600, file="{sp}.panel.png")'],
                   check=True, capture_output=True, cwd=D)
    assert (D / f"{sp}.panel.png").exists(), f"{sp}.panel.png not written"
    rgba = Image.open(D / f"{sp}.panel.png").convert("RGBA")
    im = Image.new("RGB", rgba.size, "white"); im.paste(rgba, mask=rgba.split()[3])          # transparent -> white
    from PIL import ImageOps
    bbox = ImageOps.invert(im).getbbox(); pad = 30
    im.crop((max(0, bbox[0] - pad), max(0, bbox[1] - pad), min(im.width, bbox[2] + pad), min(im.height, bbox[3] + pad))).save(D / f"{sp}.panel.png", dpi=(600, 600))
    return D / f"{sp}.panel.png", len(labels)

panels = {sp: edit_svg(sp) for sp in SPS}

# ---------------------------------------------------------------- e: JCVI inputs
gff = [l.rstrip("\n").split("\t") for l in open(ROOT / "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.gff")]
bed = {"ae": [], "sl": []}
for c, g, a, b in gff:
    bed[c[:2]].append((str(int(c[2:])), int(a), int(b), g))
for k, fn in (("ae", "aeth.bed"), ("sl", "tomato.bed")):
    rows = sorted(bed[k], key=lambda r: (int(r[0]), r[1]))
    (W / fn).write_text("".join(f"{c}\t{a - 1}\t{b}\t{g}\t0\t+\n" for c, a, b, g in rows))
anch = []; cur = []; cross = False
for line in open(ROOT / "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity"):
    m = re.match(r"## Alignment \d+:.* (\w+)&(\w+)", line)
    if m:
        if cur: anch.append(cur)
        cur = []; cross = {m.group(1)[:2], m.group(2)[:2]} == {"ae", "sl"}; continue
    am = re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)", line)
    if am and cross:
        a, b = am.groups(); cur.append((a, b) if a.startswith("Solaet3") else (b, a))
if cur: anch.append(cur)
(W / "aeth.tomato.anchors").write_text("".join("###\n" + "".join(f"{a}\t{b}\t100\n" for a, b in blk) for blk in anch))
JP = "python"
subprocess.run([JP, "-m", "jcvi.compara.synteny", "simple", str(W / "aeth.tomato.anchors"), "--qbed", str(W / "aeth.bed"),
                "--sbed", str(W / "tomato.bed")], check=True, capture_output=True, cwd=W)
# highlighted pairs: S. aethiopicum genes within 15 genes of each locus
order = {}; pos = {}
for c, a, b, g in sorted(bed["ae"], key=lambda r: (int(r[0]), r[1])):
    order.setdefault(c, []).append(g)
for c, gs in order.items():
    for i, g in enumerate(gs): pos[g] = (c, i)
loci = [l.rstrip("\n").split("\t") for l in open(ROOT / "results/tables/Table_P1_locus_coordinates.tsv") if not l.startswith("#")]
h = loci[0]; loci = [dict(zip(h, r)) for r in loci[1:] if r[0] == "aethiopicum"]
near = {}
for L in loci:
    kind = "chr8" if L["kind"] == "chr8copy" else ("sterol" if L["class"] == "sterol" else "GAME")
    if L["gene_id"] not in pos: continue
    c, i = pos[L["gene_id"]]
    for g in order[c][max(0, i - 15): i + 16]: near.setdefault(g, kind)
pairs = {a: b for blk in anch for a, b in blk}
hl = [f"{COL[near[a]]}*{a}\t{a}\t{b}\t{b}\t1\t+\n" for a, b in pairs.items() if a in near]
simple = (W / "aeth.tomato.simple").read_text().rstrip("\n") + "\n" + "".join(hl)
(W / "aeth.tomato.hl.simple").write_text(simple)
(W / "seqids").write_text(",".join(str(i) for i in range(1, 13)) + "\n" + ",".join(str(i) for i in range(1, 13)) + "\n")
(W / "layout").write_text("# y, xstart, xend, rotation, color, label, va, bed\n"
                          " .72, .08, .96, 0, #bdbdbd, , top, aeth.bed\n .28, .08, .96, 0, #bdbdbd, , bottom, tomato.bed\n"
                          "# edges\ne, 0, 1, aeth.tomato.hl.simple\n")

# ---------------------------------------------------------------- compose
import os
os.chdir(W)
from jcvi.graphics.karyotype import Karyotype
# JCVI turns on LaTeX text when a TeX install is present; keep plain Arial
mpl.rcParams.update({"text.usetex": False, "font.family": "Arial", "mathtext.fontset": "custom",
                     "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})
imgs = {sp: Image.open(panels[sp][0]) for sp in SPS}
W_IN, PW, GAP, TOP, ROWGAP, LEG, EH = 7.0, 3.2, 0.3, 0.15, 0.18, 0.56, 1.85
rh = [max(PW * imgs[sp].height / imgs[sp].width for sp in SPS[k:k + 2]) for k in (0, 2)]
H_IN = TOP + rh[0] + ROWGAP + rh[1] + LEG + EH
assert H_IN <= 9.0, H_IN
fig = plt.figure(figsize=(W_IN, H_IN))
fy = lambda y_in: 1 - y_in / H_IN                       # inches from top -> figure fraction
for k, (sp, lab) in enumerate(zip(SPS, "abcd")):
    col, row = k % 2, k // 2
    h = PW * imgs[sp].height / imgs[sp].width
    y_top = TOP + (0 if row == 0 else rh[0] + ROWGAP)
    x0 = 0.12 + col * (PW + GAP)
    ax = fig.add_axes([x0 / W_IN, fy(y_top + h), PW / W_IN, h / H_IN]); ax.imshow(imgs[sp]); ax.axis("off")
    fig.text((x0 - 0.1) / W_IN, fy(y_top - 0.02), lab, fontsize=11, fontweight="bold", va="top")
y_leg = TOP + rh[0] + ROWGAP + rh[1] + 0.08
leg = [Line2D([], [], marker="o", ls="", color=COL["GAME"], ms=6, label="GAME gene"),
       Line2D([], [], marker="s", ls="", color=COL["sterol"], ms=6, label="sterol glucosyltransferase"),
       Line2D([], [], marker="^", ls="", color=COL["chr8"], ms=6, label="chromosome-8 GAME4 copy")]
fig.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, fy(y_leg)), ncol=3, frameon=False, fontsize=7.5, handletextpad=0.3)
import numpy as np
gax = fig.add_axes([2.85 / W_IN, fy(y_leg + 0.38), 1.3 / W_IN, 0.07 / H_IN])
gax.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=mpl.colors.LinearSegmentedColormap.from_list("g", ["#f0f0f0", "#4d4d4d"]))
gax.set_xticks([0, 255]); gax.set_xticklabels(["low", "high"], fontsize=6.5); gax.set_yticks([]); gax.tick_params(length=0, pad=1)
for sdir in gax.spines.values(): sdir.set_linewidth(0.4)
fig.text(2.78 / W_IN, fy(y_leg + 0.345), "gene density (1 Mb)", fontsize=6.5, ha="right", va="center")
# e: JCVI
root = fig.add_axes([0.03, 0.0, 0.94, EH / H_IN]); root.set_xlim(0, 1); root.set_ylim(0, 1)
kt = Karyotype(fig, root, "seqids", "layout", plot_label=False, keep_chrlabels=True, generank=False, plot_circles=False)
for tr, dy, va in zip(kt.tracks, (0.07, -0.07), ("bottom", "top")):          # chromosome numbers (Arial)
    tr.update_offsets()
    for sid in tr.seqids:
        root.text(tr.offsets[sid] + tr.ratio * tr.sizes[sid] / 2, tr.y + dy, sid, fontsize=7, ha="center", va=va)
root.set_axis_off()
root.text(0.075, 0.72, "S. aethiopicum", fontsize=7.5, style="italic", ha="right", va="center")
root.text(0.075, 0.28, "tomato", fontsize=7.5, ha="right", va="center")
fig.text(0.02 / W_IN, fy(H_IN - EH + 0.02), "e", fontsize=11, fontweight="bold", va="top")
for t in root.texts:
    t.set_fontfamily("Arial")
G3 = ROOT / "figures_G3"
fig.savefig(G3 / "Fig1_chromosome_maps.pdf")
fig.savefig(W / "fig1.tmp.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
Image.open(W / "fig1.tmp.tif").convert("RGB").save(G3 / "Fig1_chromosome_maps.tif", compression="tiff_lzw", dpi=(600, 600))
fig.savefig(ROOT / "results/figures/Fig1_chromosome_maps.png", dpi=300)
print("panels a-d labels:", {sp: panels[sp][1] for sp in SPS}, "| e: blocks", len(anch), "highlighted pairs", len(hl))
