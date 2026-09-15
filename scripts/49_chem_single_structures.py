#!/usr/bin/env python
"""Paper 1 — render each SGA metabolite as its own single-structure figure.

The combined chemistry panel (scripts/45, Fig C) is useful for the pathway story, but we
also want each molecule as a standalone, publication-grade figure. RDKit draws to SVG
(true vector line art), which cairosvg then rasterises to a high-resolution PNG and wraps
into a vector PDF. Vector is the right format for chemical structures: bonds and atom
labels stay razor-sharp at any zoom, unlike the raster embedded in the combined panel.

Each figure carries a caption line (pretty name · formula · role) inside the drawing.

Input:
  results/source_data/chem/sga_metabolites.tsv   name, role, CID, formula, isomeric_smiles

Output (results/figures/chem_structures/):
  <SafeName>.pdf   vector line-art structure with caption
  <SafeName>.png   high-resolution raster (same drawing)
"""
from __future__ import annotations
import csv
from pathlib import Path
import cairosvg
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
CHEM = ROOT / "results/source_data/chem/sga_metabolites.tsv"
OUT = ROOT / "results/figures/chem_structures"

PRETTY = {"alpha-Solasonine": "α-Solasonine",
          "alpha-Solamargine": "α-Solamargine"}
# per-molecule SVG canvas (px). Glycoalkaloids are sugar-laden, so give them width.
CANVAS = {
    "Cholesterol":       (900, 900),
    "Solasodine":        (900, 900),
    "alpha-Solasonine":  (1500, 950),
    "alpha-Solamargine": (1500, 950),
}
PNG_SCALE = 3  # PNG output = canvas px * scale => crisp raster


def load():
    with CHEM.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def draw_svg(smiles, caption, w, h):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse: {smiles[:40]}")
    AllChem.Compute2DCoords(mol)
    # reserve a bottom band for the caption; draw the molecule above it
    cap_h = 64
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    opts = d.drawOptions()
    opts.bondLineWidth = 3
    opts.minFontSize = 18
    opts.maxFontSize = 30
    opts.padding = 0.06
    opts.clearBackground = True
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    svg = d.GetDrawingText()
    # RDKit declares the SVG as iso-8859-1; our caption has UTF-8 glyphs (α, ·), so
    # retag as UTF-8 or cairosvg mojibakes them.
    svg = svg.replace("iso-8859-1", "utf-8")
    # RDKit's built-in font renders no Greek alpha, so inject the caption as an SVG
    # <text> element — cairosvg draws it with a system font that has the glyph.
    cap = (f"<text x='{w/2:.0f}' y='{h - cap_h/2:.0f}' text-anchor='middle' "
           f"font-family='DejaVu Sans, Arial, sans-serif' font-size='30' "
           f"font-weight='bold' fill='#222'>{caption}</text>")
    return svg.replace("</svg>", cap + "</svg>")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = {r["name"]: r for r in load()}
    order = ["Cholesterol", "Solasodine", "alpha-Solasonine", "alpha-Solamargine"]
    for name in order:
        r = rows[name]
        disp = PRETTY.get(name, name)
        legend = f"{disp}   {r['formula']} · {r['role']}"
        w, h = CANVAS[name]
        svg = draw_svg(r["isomeric_smiles"], legend, w, h)
        safe = disp.replace("α", "alpha").replace(" ", "")
        pdf = OUT / f"{safe}.pdf"
        png = OUT / f"{safe}.png"
        cairosvg.svg2pdf(bytestring=svg.encode(), write_to=str(pdf))
        cairosvg.svg2png(bytestring=svg.encode(), write_to=str(png),
                         output_width=w * PNG_SCALE, output_height=h * PNG_SCALE,
                         background_color="white")
        print(f"{name} -> {pdf.name}, {png.name}")
    print(f"wrote {len(order)} single-structure figures to {OUT}")


if __name__ == "__main__":
    main()
