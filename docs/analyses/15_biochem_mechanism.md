# 15 — Biochemistry / putative molecular-mechanism figures (Paper 1)

## What this analysis does and why

Paper 1 argues two things about the GAME steroidal-glycoalkaloid (SGA) pathway across
the *Solanum* set: (1) *S. aethiopicum* domestication is essentially **coding-invariant**
(0–2 amino-acid changes per family relative to its wild progenitor), so the domestication
signal sits in allele frequency / regulation rather than protein sequence; and (2) the
independent domesticate *S. macrocarpon* took a **coding route**, carrying reconstructed
amino-acid substitutions on its branch (GAME4/CYP88B1 heaviest, 14).

These four scripts build the biochemistry / mechanism figure set that makes that
two-route claim legible and tests whether the *macrocarpon* coding changes are plausibly
functional or just neutral surface drift:

- **A/B — mechanism schematic** (`44`): the pathway as a node graph with a per-enzyme
  evidence strip, plus a Route A (regulatory / coding-invariant) vs Route B (coding)
  contrast panel.
- **C — chemistry context** (`45`): the actual metabolite structures the enzymes build,
  so a reader sees the sterol precursor → aminated aglycone → glycosylated bitter
  end-products.
- **D — substitution-to-structure** (`46` + `47`): every *macrocarpon*-branch
  substitution mapped onto the AlphaFold enzyme fold, classified buried vs surface by
  relative solvent accessibility, and paired with predicted stability effects (ΔΔG).

The buried/surface split is the functional-relevance readout. Substitutions packed into
the protein core are more likely to matter for catalysis/stability than solvent-exposed
ones. GAME4 carrying six buried substitutions in a 125–198 core cluster is the evidence
that the coding route is not pure neutral surface drift.

## Inputs and provenance

| Input | Used by | Provenance |
|---|---|---|
| `results/tables/Table3_GAME_inventory.tsv` | 44 | GAME family curation (analysis 04) |
| `results/tables/Table_P1_organ_contrast.tsv` | 44 | Gilo-vs-Shum frequency contrast (analysis 12) |
| `results/game_selection/perfamily_selection_summary.tsv` | 44 | RELAX/BUSTED battery (analysis 29) |
| `results/source_data/leadenz/<FAM>.mutations.txt` | 44, 46 | *macrocarpon*-branch substitutions, `<WT><pos><MUT>`, 1-based ungapped *aethiopicum* WT scaffold index (analysis, script 43) |
| `results/source_data/chem/sga_metabolites.tsv` | 45 | PubChem isomeric SMILES (see below) |
| `results/source_data/leadenz/fold/**/<FAM>_*_relaxed_rank_001*.pdb` | 46 | AlphaFold2/localColabFold monomer, relaxed rank-001 (GLBRC clusters 143004 / 143033) |
| `results/source_data/leadenz/ddg/<FAM>.ddg.tsv` | 47 | ThermoMPNN + ProteinMPNN ΔΔG (analysis 14) |

### Metabolite SMILES (script 45 input)

Isomeric SMILES were pulled from PubChem PUG-REST by a **two-step name→CID→SMILES**
lookup (the one-step `/compound/name/<name>/property/IsomericSMILES,MolecularFormula/JSON`
returned empty for these names, an API property-name quirk):

```
CID=$(curl -s "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/$NAME/cids/TXT")
curl -s "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/$CID/property/IsomericSMILES/TXT"
```

| Name | Role | CID | Formula |
|---|---|---|---|
| Cholesterol | precursor sterol | 5997 | C27H46O |
| Solasodine | aglycone | 442985 | C27H43NO2 |
| α-Solasonine | steroidal glycoalkaloid | 119247 | C45H73NO16 |
| α-Solamargine | steroidal glycoalkaloid | 73611 | C45H73NO15 |

Caveat / decision: CID-by-name is authoritative here; an earlier CID-guess pass returned
the wrong solasonine (CID 9548664, a naphthalene glycoside) and wrong tomatidine
(CID 837), so all four CIDs above were confirmed via the name→CID call before use.

## Method notes and thresholds

- **RSA / burial (script 46).** Per-residue solvent-accessible surface area (SASA) is
  computed in PyMOL with `dot_solvent=1`, `dot_density=3`, `get_area` per residue
  selection. Relative SASA `RSA = SASA / MAXASA`, where MAXASA is the Tien et al. 2013
  *theoretical* per-residue maximum ASA (Å²). A residue is **buried** if `RSA < 0.25`,
  else **surface**. Each substituted position is sanity-checked: the PDB residue identity
  must match the WT letter from the mutation file (all 40 pass, `identity_check = ok`).
- **AlphaFold gate.** Only relaxed rank-001 monomers are used; all folds pass mean
  pLDDT ≥ 70 (GAME6 91.9, GAME11 91.3, GAME18 87.7, SGT1 74.4, SGT3 71.9, SGT2 74.9;
  GAME1/2/4/7 from the earlier batch). GAME17 is **not folded** — no local WT sequence
  and 0 copies in *macrocarpon*/*torvum*, so no domestication contrast to test.
- **ΔΔG pairing (script 47).** ThermoMPNN ΔΔG (kcal/mol, >0 destabilising) on the x-axis,
  ProteinMPNN destabilisation (nats, >0 disfavoured) on the y-axis. `both_destab = 1`
  flags a substitution passing **ThermoMPNN ≥ 1.0 AND ProteinMPNN ≥ 2.0**; only
  GAME2 P324S clears both. Buried residues are ring-highlighted in the scatter.
- **Colour convention** is shared across scripts 46/47: buried = firebrick
  (`#b32121`, PyMOL `buried_c` = [0.70, 0.13, 0.13]); surface = steel-blue
  (`#4582b5`, PyMOL `surface_c` = [0.27, 0.51, 0.71]).
- **Render quality (script 46).** Each structure is ray-traced at **3000×2465 px**,
  `antialias = 2`, `hash_max = 300`, `cartoon_sampling = 20`, `ray_shadows = 1`,
  written at 600 dpi. These settings replace the earlier 1400×1150 render, which read
  soft/blurred at full page.
- **Residue pixel positions — calibration render (script 46).** To point an arrow at each
  residue we need the exact pixel PyMOL drew its sphere at. An analytic 3D→2D projection
  from `cmd.get_view()` was tried first but drifts badly on multi-domain folds (PyMOL's
  orthographic scale is not simply `fov·distance`; it landed cleanly on compact P450s like
  GAME4 but was hundreds of pixels off on SGT1/SGT3, whose long disordered tails change the
  fit). Instead, after the main render the **same view** (`get_view`/`set_view`) is
  re-rendered with the cartoon hidden and every substituted residue shown as spheres in a
  **unique hue** (evenly spaced around the HSV wheel), under **flat lighting**
  (`ambient = 1, direct = 0`, specular/shadows/depth-cue off) so each sphere renders at its
  pure RGB. This `<FAM>_calib.png` plus the residue→RGB map (`substitution_colors.tsv`) let
  script 48 recover each sphere's centroid by colour — the exact pixel, no projection maths.
  (Flat lighting matters: default ambient shading shifts e.g. `(255,0,0)` to `(255,49,49)`
  and defeats colour matching.)
- **Labeled per-structure figures (script 48).** For each enzyme, a leader-line **arrow**
  runs from a margin label to the *actual* residue on the fold — the reader no longer has to
  hunt for each sphere. The arrow target is the colour centroid detected in the calibration
  render (RGB distance < 55 to the residue's unique hue). Labels sit in the left/right margin
  (whichever half the residue is in), stacked by height so leader lines don't cross; each
  shows the substitution and its RSA, coloured firebrick (buried) or steel-blue (surface),
  with a marker dot on the residue at the arrow tip. The buried/surface count stays as a
  top-left header. Written as PNG + PDF per enzyme. (This supersedes the earlier
  corner-legend version; on-structure 3D text was rejected because GAME4's six buried
  residues pack into res 125–198 and their labels collide — the margin-plus-arrow layout
  keeps them legible.)
- **Individual metabolite structures (script 49).** Each of the four SGA metabolites is
  drawn as its own **vector** figure: RDKit emits SVG line art, cairosvg rasterises to a
  high-resolution PNG and wraps a vector PDF. Vector is the correct format for chemical
  line art — bonds/atom labels stay sharp at any zoom, unlike the raster embedded in the
  combined panel (Fig C). The caption (name · formula · role) is injected as an SVG
  `<text>` element, not RDKit's legend, because RDKit's built-in font has no Greek α
  glyph; the SVG must also be retagged `iso-8859-1 → utf-8` or cairosvg mojibakes the
  α and `·`.
- **Combined chemistry panel (script 45)** canvases were enlarged (sterols 1500²,
  glycoalkaloids 2600×1520) with heavier bonds (`bondLineWidth = 3`) and 450-dpi PNG so
  the embedded rasters read crisply at page size (fixes the earlier low-resolution look).

## Exact commands

```bash
# A/B mechanism schematic + composite, C combined chemistry, + single structures
conda activate eggplant-phase1
python scripts/44_biochem_mechanism_figure.py
python scripts/45_sga_chemistry_figure.py       # Fig C combined panel
python scripts/49_chem_single_structures.py      # one vector figure per metabolite

# D structure — step 1: PyMOL renders + burial table (pymol_render env)
conda activate pymol_render
pymol -cq scripts/46_substitution_structure.py

# D structure — step 2: composite + labeled per-structure figures (eggplant-phase1)
conda activate eggplant-phase1
python scripts/47_substitution_composite.py
python scripts/48_struct_pdf_export.py           # labeled PNG+PDF per enzyme
```

## Outputs

| File | Script | Content |
|---|---|---|
| `results/figures/Fig_P1_mechanism_A_pathway.{pdf,png}` | 44 | pathway node graph + per-enzyme evidence strip |
| `results/figures/Fig_P1_mechanism_B_routes.{pdf,png}` | 44 | Route A regulatory vs Route B coding contrast |
| `results/figures/Fig_P1_mechanism_composite.{pdf,png}` | 44 | A+B stacked |
| `results/figures/Fig_P1_mechanism_C_chemistry.{pdf,png}` | 45 | 4 metabolite structures with step labels (combined panel) |
| `results/figures/chem_structures/<Name>.{pdf,png}` | 49 | one **vector** figure per metabolite (Cholesterol, Solasodine, alpha-Solasonine, alpha-Solamargine) |
| `results/source_data/leadenz/struct/<FAM>_substructure.png` | 46 | 9 per-enzyme ray-traced renders (**3000×2465**, 600 dpi) |
| `results/source_data/leadenz/struct/<FAM>_substructure_labeled.{png,pdf}` | 48 | per-enzyme figure with leader-line arrows to each residue (buried/surface) |
| `results/source_data/leadenz/struct/<FAM>_calib.png` | 46 | unique-hue flat-lit calibration render (recovers exact residue pixels) |
| `results/source_data/leadenz/struct/substitution_burial.tsv` | 46 | family/pos/wt/mut/pdb_resn/rsa/class/identity_check |
| `results/source_data/leadenz/struct/substitution_colors.tsv` | 46 | family/pos/sub/class/rsa/r/g/b — residue → calibration hue for arrow targeting |
| `results/figures/Fig_P1_mechanism_D_structure.{pdf,png}` | 47 | GAME4 hero + 8 small multiples + burial bars + ΔΔG scatter |

## Key results (for the manuscript)

- 40 *macrocarpon*-branch substitutions mapped across 9 enzymes: **13 buried / 27 surface**,
  all identity checks `ok`.
- **GAME4/CYP88B1** carries the heaviest load (14 substitutions) and the most buried
  (6): V125I, H136R, P143S, L149F, H182Y, V198I — a **core cluster spanning residues
  125–198**. This is the structural evidence that the coding route is not neutral surface
  drift.
- Other buried counts: GAME7 3, GAME2 2, GAME1 1, GAME11 1; GAME6 / GAME18 / SGT3 / SGT1
  carry only surface substitutions. SGT2 has 0 *macrocarpon* substitutions (excluded).
- Only **GAME2 P324S** passes both stability filters (ThermoMPNN 1.22, ProteinMPNN 4.84);
  most substitutions are near-neutral or mildly destabilising by ΔΔG, so the functional
  argument rests on burial + clustering, not on any single large predicted ΔΔG.

## Tool / software versions (pinned)

- **eggplant-phase1** (scripts 44/45/47/48/49): Python 3.10.20, matplotlib **3.4.3**,
  numpy 1.26.4, RDKit **2024.03.4**, Pillow 12.3.0, **cairosvg 2.9.1** (SVG→PDF/PNG).
- **pymol_render** (script 46): Python 3.11.15, PyMOL (open-source) 3.1.0.
- MAXASA reference: Tien et al. 2013 (theoretical maximum ASA).
- AlphaFold: localColabFold / ColabFold `colabfold_batch --num-models 5 --num-recycle 3
  --rank plddt --amber --use-gpu-relax`, remote MMseqs2 MSA (api.colabfold.com).

## Decisions, deviations, caveats

- **matplotlib was downgraded 3.10.9 → 3.4.3** in `eggplant-phase1` as a side-effect of
  installing RDKit 2024.03.4 (RDKit's conda dependency solve pinned it back, also setting
  numpy 1.26.4). Scripts 44/45/47 run under this downgraded matplotlib. Flagged here
  because it is an environment change a reviewer / re-runner would hit.
- **cairosvg 2.9.1** was pip-installed into `eggplant-phase1` (script 49) for true-vector
  SVG→PDF/PNG conversion. Verified it did **not** disturb matplotlib 3.4.3 / numpy 1.26.4 /
  RDKit 2024.03.4.
- The **composite (script 47) downsamples** each render on load (hero ≤1900 px, small
  multiples ≤1100 px). Embedding the full 3000-px rasters made the composite PDF write
  stall / error; the panels display small, so downsampling keeps the PDF light without
  visible quality loss.
- **Display-figure split and panel letters (revised 2026-09-19).** The four scripts were
  originally lettered A/B (44), C (45), D (46+47) as if one combined figure, but they ship
  as three separate display figures: Figure 16 = mechanism composite (panels A pathway,
  B routes); Figure 14 = chemistry (`45`); Figure 15 = substitution-to-structure (`47`).
  The orphan "C"/"D" title prefixes were removed from scripts 45 and 47 so Figures 14 and
  15 stand alone; Figure 15's three real panels are now labelled A (structure gallery),
  B (burial split), C (stability scatter). All panel letters are bold, uppercase, 11 pt
  per the global figure-labelling standard.
- **Greek α + encoding in script 49:** captions are injected as an SVG `<text>` element
  (RDKit's font lacks α), and the SVG is retagged `iso-8859-1 → utf-8` before cairosvg
  reads it, or α/`·` mojibake. Do not remove either step.
- The **two-step PubChem lookup** is intentional; the one-step property-by-name call
  returns empty for these compounds. Do not "simplify" it back.
- **GAME17 is deliberately not folded** (no local sequence; no *macrocarpon*/*torvum*
  copies → no contrast). The panel therefore covers 10/11 GAME/SGT families for structure
  and 9 for substitution mapping (SGT2 has no *macrocarpon* substitutions).
- Mutation positions are **1-based ungapped *aethiopicum* WT scaffold indices** (from
  script 43), verified ≤ each WT length and matching AlphaFold PDB numbering; this is why
  the per-residue identity sanity check passes for all 40.
- These figures are **hypothesis-generating**: no GAME family survives BH correction in
  the organ-contrast or selection scans, and only GAME4 is nominally significant in
  BUSTED (p = 0.0125, q = 0.125). The structural burial evidence is presented as
  consistent-with, not proof-of, functional divergence on the *macrocarpon* branch.
```
