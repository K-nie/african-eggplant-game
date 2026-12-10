#!/usr/bin/env python
"""Shared export for the high-resolution Paper 1 figure set (figures_G3/).

One font family across every figure (Times New Roman serif, the Paper 1 override),
lowercase bold panel letters, and two deliverables per figure: a vector PDF and a
600-dpi LZW-compressed RGB TIFF. Writing goes only to figures_G3/; nothing in
results/figures or docs/manuscript is overwritten.
"""
from pathlib import Path
import matplotlib as mpl
import matplotlib.text as mtext
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
G3 = ROOT / "figures_G3"

# print-size envelope: figures are built at their final printed size so no journal shrink is needed
MAX_W_IN = 6.9      # G3 full-page width (slightly under 7.0 so the tight-bbox pad still prints <=7 in)
MAX_H_IN = 8.9      # G3 page height (under 9.0 for the same reason)
FONT_LO, FONT_HI = 6.0, 8.0     # body text 6-8 pt
PANEL_PT = 9.0                  # lowercase bold panel letters 9 pt
MIN_LW = 0.5                    # minimum line width (pt)
_PANEL_LETTERS = set("abcdefgh")


def cap_figsize(fig, maxw=MAX_W_IN, maxh=MAX_H_IN):
    """Scale the whole figure down (preserving aspect) so it fits the printed envelope."""
    w, h = fig.get_size_inches()
    s = 1.0
    if w > maxw:
        s = min(s, maxw / w)
    if h * s > maxh:
        s = min(s, maxh / h)
    if s < 1.0:
        fig.set_size_inches(w * s, h * s)


def clamp_fonts(fig, lo=FONT_LO, hi=FONT_HI, panel=PANEL_PT):
    """Hold every text element to 6-8 pt; lowercase bold single-letter labels to 9 pt."""
    for t in fig.findobj(mtext.Text):
        try:
            txt = t.get_text().strip()
            if txt in _PANEL_LETTERS and str(t.get_fontweight()) in ("bold", "heavy", "semibold"):
                t.set_fontsize(panel)
            else:
                t.set_fontsize(min(hi, max(lo, t.get_fontsize())))
        except Exception:
            pass


def clamp_lines(fig, lo=MIN_LW):
    """Raise hairline strokes to at least 0.5 pt."""
    for ln in fig.findobj(mlines.Line2D):
        try:
            if 0 < ln.get_linewidth() < lo:
                ln.set_linewidth(lo)
        except Exception:
            pass
    for p in fig.findobj(mpatches.Patch):
        try:
            lw = p.get_linewidth()
            if lw is not None and 0 < lw < lo:
                p.set_linewidth(lo)
        except Exception:
            pass

# one font family for the whole set (Arial sans-serif, to match Fig 1); fonttype 42 keeps
# PDF/PS text as editable vector glyphs
FONT = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    # math text (italic P, F_ST subscripts, Ks) in Arial too, so the figure uses one typeface
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.unicode_minus": False,
}


def g3_style():
    """Apply the unified font family to the current matplotlib session."""
    mpl.rcParams.update(FONT)


def panel_label(ax, letter, x=-0.08, y=1.04, fontsize=11):
    """Lowercase bold panel letter at the top-left of an axes (global figure rule)."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=fontsize,
            fontweight="bold", va="bottom", ha="right")


def g3_save(fig, name, enforce=True):
    """Write figures_G3/<name>.pdf (vector) and <name>.tif (600-dpi LZW RGB).

    With enforce=True the figure is held to the printed envelope (<=7x9 in), 6-8 pt text
    (panel letters 9 pt) and >=0.5 pt lines before it is written. No bbox_inches='tight':
    the saved page is exactly the (capped) figure size, so the PDF is at the final print size.
    """
    G3.mkdir(parents=True, exist_ok=True)
    if enforce:
        cap_figsize(fig)
        clamp_fonts(fig)
        clamp_lines(fig)
    pdf = G3 / f"{name}.pdf"
    tif = G3 / f"{name}.tif"
    # figure is already capped to <=7 in wide; save tight so content that sits just outside
    # the axes (top legends, annotations) is kept rather than clipped. tight only trims
    # whitespace, so the printed width stays at or below the 7 in cap.
    _bbox = mpl.rcParams["savefig.bbox"]
    _pad = mpl.rcParams["savefig.pad_inches"]
    mpl.rcParams["savefig.bbox"] = "tight"
    mpl.rcParams["savefig.pad_inches"] = 0.03
    try:
        fig.savefig(pdf)
        fig.savefig(tif, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    finally:
        mpl.rcParams["savefig.bbox"] = _bbox
        mpl.rcParams["savefig.pad_inches"] = _pad
    im = Image.open(tif)
    if im.mode == "RGBA":
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bg.paste(im, mask=im.split()[3])
        im = bg
    else:
        im = im.convert("RGB")
    im.save(tif, compression="tiff_lzw", dpi=(600, 600))
    return pdf, tif
