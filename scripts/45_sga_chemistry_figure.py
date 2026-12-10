#!/usr/bin/env python
"""Paper 1 — chemistry context panel for the steroidal glycoalkaloid (SGA) pathway.

Renders the actual metabolite structures along the pathway so the reader sees what
the GAME/SGT enzymes build: a C27 sterol precursor, the aminated steroidal aglycone,
and the two glycosylated end-products that carry the bitterness/toxicity. Structures
are drawn with RDKit from cached PubChem isomeric SMILES (results/source_data/chem/).

Input:
  results/source_data/chem/sga_metabolites.tsv   name, role, CID, formula, SMILES

Output (results/figures/):
  Fig_P1_mechanism_C_chemistry.{pdf,png}   4-structure pathway strip with step labels
"""
from __future__ import annotations
import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
# Paper 1 font override: Times New Roman 10 pt, serif, for
# the matplotlib overlay text (step labels, captions, panel letters). The in-molecule
# atom labels are drawn by RDKit's Cairo backend, which carries its own glyph set and
# is not a matplotlib text path -- those stay as RDKit renders them.
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
})
from matplotlib.patches import FancyArrowPatch
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem import AllChem
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CHEM = ROOT / "results/source_data/chem/sga_metabolites.tsv"
FIGDIR = ROOT / "results/figures"

C_EDGE = "#5b5648"
STEP_BACK = "backbone oxidation +\ntransamination\n(GAME6/7/8/11/4/12)"
STEP_GLY = "glycosylation\n(GAME1/17/18/2)"


def formula_sub(f):
    """Render a molecular formula with numeric subscripts as mathtext, e.g. C27H46O -> C_{27}H_{46}O."""
    import re
    return "$\\mathrm{" + re.sub(r"(\d+)", r"_{\1}", f) + "}$"


def load():
    with CHEM.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def render_mol(smiles, w=700, h=700):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse: {smiles[:40]}")
    AllChem.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = d.drawOptions()
    opts.bondLineWidth = 3
    # larger in-structure atom labels so they print >=6 pt at the final figure size
    opts.minFontSize = 34
    opts.maxFontSize = 48
    opts.padding = 0.05
    opts.clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    import io
    from PIL import Image
    return np.array(Image.open(io.BytesIO(d.GetDrawingText())))


def main():
    rows = load()
    order = ["Cholesterol", "Solasodine", "alpha-Solasonine", "alpha-Solamargine"]
    by = {r["name"]: r for r in rows}

    fig = plt.figure(figsize=(12.5, 7.4))
    # No suptitle (global rule): the caption carries the descriptive title.

    pretty = {"alpha-Solasonine": "α-Solasonine",
              "alpha-Solamargine": "α-Solamargine"}
    # top row: compact steroid precursor + aglycone; bottom row: wide glycoalkaloids
    # canvas sizes are ~2x the on-page footprint so the embedded raster stays crisp
    plan = {
        "Cholesterol":       (dict(pos=[0.03, 0.56, 0.30, 0.36]), 1500, 1500),
        "Solasodine":        (dict(pos=[0.40, 0.56, 0.30, 0.36]), 1500, 1500),
        "alpha-Solasonine":  (dict(pos=[0.02, 0.02, 0.46, 0.38]), 2600, 1520),
        "alpha-Solamargine": (dict(pos=[0.52, 0.02, 0.46, 0.38]), 2600, 1520),
    }
    for name in order:
        r = by[name]
        cfg, w, h = plan[name]
        ax = fig.add_axes(cfg["pos"])
        ax.imshow(render_mol(r["isomeric_smiles"], w, h))
        ax.axis("off")
        disp = pretty.get(name, name)
        # Metabolite identifier as an in-axes label, not a matplotlib title: the
        # structures are meaningless without their names, so the name+formula
        # stays on the art while the descriptive title lives in the caption.
        ax.text(0.5, 1.0, f"{disp}   ({formula_sub(r['formula'])} · {r['role']})",
                transform=ax.transAxes, ha="center", va="bottom", fontsize=8.4,
                color="#274d2f" if "glycoalkaloid" in r["role"] else "#333",
                fontweight="bold")

    ov = fig.add_axes([0, 0, 1, 1]); ov.axis("off")
    ov.set_xlim(0, 1); ov.set_ylim(0, 1)

    def arrow(x0, x1, y, label):
        ov.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>",
                     mutation_scale=18, lw=1.8, color="#6b6455"))
        ov.text((x0 + x1) / 2, y + 0.03, label, ha="center", va="bottom",
                fontsize=7.2, style="italic", color="#555")

    # backbone step (cholesterol -> solasodine, within top row)
    arrow(0.335, 0.395, 0.74, STEP_BACK)
    # glycosylation step: the aglycone (top) branches to both glycoalkaloids (bottom)
    gly_kw = dict(arrowstyle="-|>", mutation_scale=16, lw=1.8, color="#6b6455")
    ov.add_patch(FancyArrowPatch((0.50, 0.555), (0.29, 0.465),
                 connectionstyle="arc3,rad=0.22", **gly_kw))   # -> alpha-solasonine
    ov.add_patch(FancyArrowPatch((0.60, 0.555), (0.73, 0.465),
                 connectionstyle="arc3,rad=-0.22", **gly_kw))  # -> alpha-solamargine
    ov.text(0.545, 0.508, STEP_GLY, ha="center", va="center", fontsize=7.2,
            style="italic", color="#555")
    ov.text(0.50, 0.015, "bitter, antinutritional end products (glycosides of the same aglycone)",
            fontsize=7.4, color="#274d2f", ha="center", style="italic")

    FIGDIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGDIR / f"Fig_P1_mechanism_C_chemistry.{ext}",
                    bbox_inches="tight", dpi=450 if ext == "png" else None)
    plt.close(fig)
    print("wrote Fig_P1_mechanism_C_chemistry to", FIGDIR)


if __name__ == "__main__":
    main()
