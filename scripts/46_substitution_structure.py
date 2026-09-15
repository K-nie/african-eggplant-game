"""Paper 1 — map S. macrocarpon-branch substitutions onto AlphaFold enzyme folds.

Run under PyMOL:  pymol -cq scripts/46_substitution_structure.py

For every lead GAME/SGT enzyme that carries reconstructed macrocarpon-branch
substitutions, this:
  (1) loads the relaxed rank-001 AlphaFold monomer (aethiopicum WT scaffold),
  (2) computes per-residue solvent-accessible surface area (SASA) in PyMOL and the
      relative SASA (RSA = SASA / Tien-2013 theoretical max), classifying each
      substituted residue as buried (RSA < 0.25) or surface-exposed,
  (3) ray-traces a cartoon with the substituted residues shown as spheres, coloured
      buried = firebrick, surface = steel-blue,
  (4) writes a per-enzyme substitution table.

The buried/surface split is the functional-relevance readout: substitutions packed
into the protein core are more likely to matter for catalysis/stability than those
sitting on a solvent-exposed surface.

Inputs:
  results/source_data/leadenz/<FAM>.mutations.txt                 <WT><pos><MUT> list
  results/source_data/leadenz/fold/**/<FAM>_*_relaxed_rank_001*.pdb   AlphaFold monomer

Outputs:
  results/source_data/leadenz/struct/<FAM>_substructure.png      ray-traced render
  results/source_data/leadenz/struct/substitution_burial.tsv     pos/wt/mut/rsa/burial
"""
import os
import glob
import re
import colorsys
from pymol import cmd

ROOT = "/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis"
LEAD = f"{ROOT}/results/source_data/leadenz"
OUT = f"{LEAD}/struct"
os.makedirs(OUT, exist_ok=True)

# Tien et al. 2013 theoretical maximum ASA (Å²), used for RSA normalisation.
MAXASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLU": 223.0, "GLN": 225.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
AA1TO3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "E": "GLU",
    "Q": "GLN", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}
RSA_BURIED = 0.25

# Render resolution. High pixel count + antialias=2 is what makes the ray-traced
# structure crisp rather than soft/blurred when viewed full-page.
RAY_W, RAY_H = 3000, 2465

FAMILIES = ["GAME4", "GAME1", "GAME7", "GAME2", "GAME6", "GAME18",
            "SGT3", "GAME11", "SGT1"]  # SGT2 has 0 macrocarpon substitutions


def find_pdb(fam):
    hits = glob.glob(f"{LEAD}/fold/{fam}_*relaxed_rank_001*.pdb")
    hits += glob.glob(f"{LEAD}/fold/{fam}/{fam}_*relaxed_rank_001*.pdb")
    return hits[0] if hits else None


def read_muts(fam):
    p = f"{LEAD}/{fam}.mutations.txt"
    out = []
    if not os.path.exists(p):
        return out
    for tok in open(p).read().split():
        m = re.match(r"^([A-Z])(\d+)([A-Z])$", tok.strip())
        if m:
            out.append((m.group(1), int(m.group(2)), m.group(3)))
    return out


def render_one(fam, rows):
    tsv_rows = []
    color_rows = []
    pdb = find_pdb(fam)
    if pdb is None:
        print(f"[{fam}] no PDB; skip")
        return tsv_rows, color_rows
    cmd.reinitialize()
    cmd.load(pdb, fam)
    cmd.set_color("buried_c", [0.70, 0.13, 0.13])    # firebrick
    cmd.set_color("surface_c", [0.27, 0.51, 0.71])   # steel-blue
    cmd.set("dot_solvent", 1)      # SASA (not molecular surface)
    cmd.set("dot_density", 3)

    buried, surface = [], []
    res_meta = []   # (pos, sub, cls) for screen-coord projection
    for wt1, pos, mut1 in rows:
        sel = f"{fam} and resi {pos}"
        resn = None
        cmd.iterate(f"{sel} and name CA", "stored_resn.append(resn)",
                    space={"stored_resn": (r := [])})
        if r:
            resn = r[0]
        sasa = cmd.get_area(sel)
        maxasa = MAXASA.get(resn, MAXASA.get(AA1TO3.get(wt1), 200.0))
        rsa = sasa / maxasa if maxasa else float("nan")
        cls = "buried" if rsa < RSA_BURIED else "surface"
        (buried if cls == "buried" else surface).append(pos)
        res_meta.append((pos, f"{wt1}{pos}{mut1}", cls, f"{rsa:.3f}"))
        # sanity: PDB residue identity should match the WT letter from the mut file
        match = (resn == AA1TO3.get(wt1))
        tsv_rows.append((fam, pos, wt1, mut1, resn or "NA",
                         f"{rsa:.3f}", cls, "ok" if match else "MISMATCH"))

    # styling
    cmd.hide("everything", fam)
    cmd.show("cartoon", fam)
    cmd.color("grey80", fam)
    cmd.set("cartoon_transparency", 0.15, fam)
    for pos in surface:
        cmd.show("spheres", f"{fam} and resi {pos}")
        cmd.color("surface_c", f"{fam} and resi {pos}")
    for pos in buried:
        cmd.show("spheres", f"{fam} and resi {pos}")
        cmd.color("buried_c", f"{fam} and resi {pos}")
    cmd.set("sphere_scale", 0.9)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("ambient", 0.4)
    cmd.set("spec_reflect", 0.2)
    # sharpen: full antialiasing + high-res sampling to kill the soft/blur look
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 0)
    cmd.set("hash_max", 300)
    cmd.set("cartoon_sampling", 20)
    cmd.set("ray_shadows", 1)
    cmd.set("orthoscopic", 1)
    cmd.viewport(RAY_W, RAY_H)
    cmd.orient(fam)
    view = cmd.get_view()          # freeze the view so the calib pass matches exactly
    cmd.ray(RAY_W, RAY_H)
    png = f"{OUT}/{fam}_substructure.png"
    cmd.png(png, dpi=600)

    # Calibration pass: recovering exact render pixels for each residue analytically is
    # fragile (PyMOL's orthographic scale is not simply fov*distance, so a projection
    # formula drifts on multi-domain folds). Instead, re-render the SAME view with every
    # substituted residue as spheres in a UNIQUE colour; script 48 finds each colour's
    # centroid in this image to get the pixel PyMOL actually drew — exact, no math.
    cmd.set_view(view)
    cmd.hide("everything", fam)
    cmd.set("ray_opaque_background", 1)   # solid white bg for clean colour detection
    # flat, unshaded lighting so each sphere renders at its PURE hue — ambient shading
    # otherwise shifts e.g. (255,0,0) to (255,49,49) and defeats colour matching.
    cmd.set("ambient", 1.0)
    cmd.set("direct", 0.0)
    cmd.set("specular", 0)
    cmd.set("spec_reflect", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("depth_cue", 0)
    for i, (pos, sub, cls, rsa) in enumerate(res_meta):
        h = i / max(1, len(res_meta))
        cr, cg, cb = colorsys.hsv_to_rgb(h, 1.0, 1.0)
        cname = f"calib_{i}"
        cmd.set_color(cname, [cr, cg, cb])
        cmd.show("spheres", f"{fam} and resi {pos}")
        cmd.color(cname, f"{fam} and resi {pos}")
        color_rows.append((fam, pos, sub, cls, rsa,
                           round(cr * 255), round(cg * 255), round(cb * 255)))
    cmd.ray(RAY_W, RAY_H)
    cmd.png(f"{OUT}/{fam}_calib.png", dpi=600)
    print(f"[{fam}] buried={len(buried)} surface={len(surface)} -> {png}")
    return tsv_rows, color_rows


def main():
    all_rows = []
    colors = []
    for fam in FAMILIES:
        rows, crows = render_one(fam, read_muts(fam))
        all_rows += rows
        colors += crows
    tsv = f"{OUT}/substitution_burial.tsv"
    with open(tsv, "w") as fh:
        fh.write("family\tpos\twt\tmut\tpdb_resn\trsa\tclass\tidentity_check\n")
        for r in all_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("wrote", tsv, f"({len(all_rows)} substitutions)")

    col = f"{OUT}/substitution_colors.tsv"
    with open(col, "w") as fh:
        fh.write("family\tpos\tsub\tclass\trsa\tr\tg\tb\n")
        for r in colors:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("wrote", col, f"({len(colors)} residue calib colours)")


main()
