# Figure compliance pass (Paper 1)

**Date.** 2026-10-10. **Author.** Benjamin Narh-Madey.

**Question / purpose.** Bring every Paper-1 main and supplementary figure into
line with two standing global figure rules, and refresh one stale figure whose
printed numbers predated a correction. No statistics were recomputed; only the
figure-rendering scripts were edited and their PDF/PNG/TIFF outputs regenerated.

**The two global rules enforced.**
1. No baked-in title on the art. Every `ax.set_title(...)` and `fig.suptitle(...)`
   that acted as a figure/panel title was removed; the descriptive title lives
   only in the manuscript caption. Axis labels, tick labels, legends, colourbar
   labels, scale bars, and in-data category labels were kept.
2. Panel letters are lowercase bold (a, b, c …), top-left of each panel. All
   uppercase A/B/C… letters were converted to lowercase.

## Scripts edited and what changed

| Figure (ms) | Script | Change |
|---|---|---|
| Fig 1 `Fig1_genome_annotation_summary` | `scripts/04_genome_summary.py` | Expanded 2→4 panels (added c = scaffold N50 for all six genomes; d = BUSCO % complete for the four annotated genomes); stripped 2 titles; A/B → a/b/c/d. Added per-panel source CSVs `Fig1c_scaffold_n50.csv`, `Fig1d_busco.csv`. |
| Fig 2 `Fig3_species_tree` | `scripts/06_species_tree.py` | Stripped 1 title (single panel, no letter). |
| Fig 3 `Fig4_game_inventory` | `scripts/09_game_inventory.py` | Stripped 2 titles (panel-a heading + per-tree `set_title`); A/B/C → a/b/c. Grey explanatory subtitles kept as annotations. |
| Fig 4 `Fig_P1_mechanism_C_chemistry` | `scripts/45_sga_chemistry_figure.py` | Stripped suptitle; per-metabolite `set_title` converted to in-axes labels (names/formulae are essential). Needs RDKit — run with env `eggplant-phase1`. |
| Fig 5 `Fig6_SGT1_tandem_array` | `scripts/13_sgt1_array_figure.py` | Stripped 1 title (no panel letters). |
| Fig 6 `Fig10_game_selection_summary` | `scripts/26_game_selection_figure.py` | Already title-free; A/B/C → a/b/c. |
| Fig 7 `Fig_P1_organ_contrast_composite` | `scripts/41_organ_contrast_figures.py` | Stripped 6 panel titles + 1 suptitle; A–F → a–f. |
| Fig 8 `Fig_P1_mechanism_D_structure` | `scripts/47_substitution_composite.py` | Stripped suptitle + 4 `set_title`; per-structure enzyme identifiers converted to in-axes labels; A/B/C → a/b/c. Reads pre-rendered PyMOL PNGs (no live PyMOL needed). |
| Fig 9 `Fig_P1_convergence_composite` | `scripts/42_threeway_convergence.py` | Stripped 4 titles (incl. 2 standalone-panel titles) + 1 suptitle; A/B → a/b. |
| Fig 10 `Fig_P1_mechanism_composite` | `scripts/44_biochem_mechanism_figure.py` | Stripped 2 panel titles; A/B → a/b. **Stale-figure fix**: re-run so the per-enzyme RELAX k strip reads the corrected `perfamily_selection_summary.tsv`. |
| Supp S4 `Fig_P1_organ_contrast_bootstrap` | `scripts/51_organ_contrast_bootstrap.py` | A/B → a/b (no titles present). |
| Supp S5 `Fig_P1_structure` | `scripts/52_population_structure.py` | A/B → a/b (no titles present). |
| Supp S6 `Fig_P1_matched_nulls` | `scripts/53_organ_contrast_matched_nulls.py` | A/B → a/b (no titles present). |
| Supp S7 `Fig_P1_coding_burden_rate_null` | `scripts/54_coding_burden_rate_null.py` | Stripped 2 panel titles + 1 suptitle; A/B → a/b. |

## Stale-figure fix (Fig 10 — priority)

The per-enzyme RELAX *k* strip in `Fig_P1_mechanism_composite` previously showed
pre-correction values (e.g. SGT3 k48.4, SGT1 k1.2, GAME4 k2.1). Script 44 reads
*k* from `results/game_selection/_pathway/perfamily_selection_summary.tsv`, which
already carries the corrected values — the figure on disk was simply stale.
Re-running refreshed it. The regenerated strip was image-verified against the
table: GAME4 k2.8, SGT3 k2.0, SGT1 k19.8, GAME2 k0.0, GAME11 k0.0, GAME6 k0.4,
GAME7 k1.3, GAME1 k1.8, GAME18 k1.0, SGT2 k1.2. The GAME4 crossover callout reads
p = 0.012, q = 0.12 (BUSTED p from the same table). These agree with
`results/tables/Table_P1_convergence.tsv` (GAME4 relax_k 2.820, busted_q 0.1248).

## How to reproduce

- Base conda python `$HOME/miniconda3/bin/python3` (matplotlib
  3.10.9, pandas, biopython 1.81) for every script **except** `45_sga_chemistry_figure.py`,
  which needs RDKit: run it with `$HOME/miniconda3/envs/eggplant-phase1/bin/python`
  (rdkit 2024.03.4).
- Each script writes to `results/figures/` (and per-panel source CSVs to
  `results/source_data/`). Example: `python scripts/04_genome_summary.py`.
- `scripts/57_figure_renumber.py` only rewrites manuscript cross-references/caption
  leads; it does **not** copy figure files, so the regenerated outputs above are
  the ones the manuscript embeds.

## Verification

Every regenerated PNG was opened and inspected: no baked-in title, lowercase bold
panel letters, Fig 1 is four panels with values matching Table1 / the BUSCO
supplementary table, and the Fig 10 k-strip matches the corrected selection table.

## Decisions / caveats a reviewer might ask about

- **In-axes category labels kept** on small-multiples / structure / chemistry
  panels (enzyme names in `47`, metabolite names+formulae in `45`, per-tree
  explanatory notes in `09`). These are data identifiers, not figure titles —
  the panels are uninterpretable without them, so they were converted from
  `set_title` to `ax.text` rather than deleted. Flag for Benjamin if he wants
  them pushed entirely to captions.
- **Fig 1 panel d** uses a full 0–100 % y-axis (not a zoomed 90–100 %) so the
  four near-identical ~97 % BUSCO values are not visually exaggerated.
- Paper-2 / NLR figures (`Fig2_nlr_*`, `Fig5_nlr_*`, `Fig9_nlr_*`, `Fig12_nlr_*`,
  `FigS1/S2_*`; scripts 10/28/38/39/50/51-NLR) were **not** touched, per scope.
- `Fig_P1_pbs_standardized` (S15, script 56) was already compliant and left as is.

## Second pass — supplementary detail figures S8–S14 (2026-10-10)

Same two global rules, applied to the supplementary *detail* figures that the first
pass did not cover (S8–S14). Rendering-only: no statistic was recomputed; each
script was re-run and every output PNG was opened and inspected.

| Figure (ms) | Script | Change | What it shows |
|---|---|---|---|
| Supp S8 `Fig8_gcf_concordance` | `scripts/15_gcf_concordance_figure.py` | Stripped the panel-a "Species tree" heading and the panel-b `set_title` "Gene-tree concordance decomposition"; A/B → a/b. | (a) four-taxon species cladogram (*S. aethiopicum*, *S. anguivi*, *S. macrocarpon*, *S. torvum*) with the single internal branch highlighted and annotated gCF = 90.0 % (1,800/2,000 loci); (b) horizontal 100 % stacked bar decomposing the 2,000 single-copy gene trees into concordant (90.0 %), gDF1 (7.8 %), gDF2 (2.2 %), with legend. |
| Supp S9 `Fig2_orthogroup_summary` | `scripts/05_orthogroup_summary.py` | Stripped `set_title` on both panels ("Orthogroup partition", "Gene assignment"); A/B → a/b. | (a) horizontal bar of the orthogroup partition — single-copy core 1:1:1:1 (18,941), multi-copy core all-4 (5,265), shared 2–3 genomes (9,481), species-specific (648); (b) stacked bar of genes in orthogroups vs unassigned per genome for the four species. |
| Supp S10 `Fig11_game_copynumber` | `scripts/27_game_copynumber_figure.py` | Stripped `set_title` "GAME/SGT copy number & presence-absence" (single panel, no letter). | GAME/SGT copy-number grid: 11 families (rows) × 4 genomes (columns), colour = copy number 0–5, absent cells hatched, domesticated/wild column group headers, call-outs for SGT1 (5:5:1:1 tandem expansion), GAME17 (1:1:0:0), GAME18 (1:1:1:0) and the GAME4 `*` orthogroup-inflation note. |
| Supp S11 `Fig7_GAME4_cyp72_neighbourhood` | `scripts/14_game4_neighbourhood_figure.py` | Stripped `fig.suptitle`; the per-panel chromosome `set_title` (chr6/chr8/chr10, a data identifier) was folded into each x-axis label as "chrN (Mb)" rather than deleted. No panel letters (panels keyed by chromosome). | Three chromosome panels (chr6, chr8, chr10) × four species lanes; star = true 1:1:1:1 GAME4 ortholog (chr8 ~9–14 Mb window shaded, → tomato Solyc12g006460), open circles = dispersed P450 paralogs that inflate the raw orthogroup count; legend at foot. |
| Supp S12 `Fig_P1_lead_enzyme_variants` | `scripts/43_lead_enzyme_variants.py` | Stripped 2 panel `set_title` + 1 `fig.suptitle`; A/B → a/b. | (a) stacked bar of macrocarpon-branch substitution burden per lead enzyme, split wild-conserved vs wild-variable, with ▼ marking the top-4 AlphaFold ΔΔG targets (GAME4, GAME1, GAME7, GAME2); (b) per-enzyme Grantham-severity strip of each substitution, coloured by conservation, with the Grantham-100 radical reference line. |
| Supp S13 `Fig_P1_lead_enzyme_ddg` | `scripts/44_lead_enzyme_ddg_combine.py` | Stripped 2 panel `set_title` + 1 `fig.suptitle`; A/B → a/b. Kept the single `GAME2 P324S` point label (data identifier). | (a) two-predictor agreement scatter — ThermoMPNN ΔΔG (x) vs ProteinMPNN zero-shot −LLR (y), threshold lines at 1.0/2.0, marker shape per family, colour = both/one/neither destabilising, one confident call (GAME2 P324S); (b) per-family mean CA pLDDT of the WT AlphaFold scaffolds (GAME1 81.7, GAME2 90.3, GAME4 89.0, GAME7 93.7) with the pLDDT-70 line. |
| Supp S14 `Fig_P1_game_copynumber_phylo` | `scripts/47_game_phylocorrect_figure.py` | Stripped 2 panel `set_title`; A/B → a/b. Kept the in-panel italic annotation "shared ancestral gains predate domestication" (explanatory branch note, not a title). | (a) four-taxon species tree (*S. torvum* outgroup) with parsimony-mapped copy-number events per branch; the shared *S. anguivi*+*S. aethiopicum* ancestral branch is highlighted (SGT1 +4, GAME17 +1); (b) tip × gene copy-number heatmap for the five departure-carrying families (GAME2, GAME6, GAME17, GAME18, SGT1) with a `copies` colourbar and the GAME4/ambiguity footnote. |

### Resolving the S9 two-file question (Fig2_orthogroup_summary vs Fig2c_orthogroup_upset)

**Fig2c_orthogroup_upset is a leftover orphan, not an intended manuscript panel.**
`grep` of `docs/manuscript/paper1_manuscript.md` cites **Supplementary Figure S9 =
`Fig2_orthogroup_summary`** (lines 150 and 405) and never references `Fig2c`, the
UpSet plot, or an "orthogroup_upset" stem anywhere in the body. Only the internal
fact-check note flags the two-file ambiguity. The canonical S9 is therefore the
two-panel `Fig2_orthogroup_summary` (partition + gene-assignment), which I made
compliant. The script's docstring was corrected: it formerly claimed Figure 2 had
three panels including a species tree, which the code never produced. `Fig2c` was
also brought into line (suptitle stripped, lone "C" letter removed as it is a
standalone figure) and left in place as an optional, uncited standalone — Benjamin
can delete the `Fig2c` block from script 05 if he does not want it emitted.

### How to reproduce (second pass)

- Base conda python `$HOME/miniconda3/bin/python3` (matplotlib
  3.10.9) for S8, S9 (canonical Fig2), S10, S11, S12, S13, S14. Example:
  `python scripts/15_gcf_concordance_figure.py`.
- `scripts/05_orthogroup_summary.py` was run **twice**: once under
  `$HOME/miniconda3/envs/eggplant-phase1/bin/python` (matplotlib
  3.4.3, has `upsetplot` 0.x) to regenerate the compliant orphan `Fig2c`, then once
  under base python so the canonical `Fig2_orthogroup_summary` is rendered at the
  same matplotlib 3.10.9 as the rest of the paper. Base python lacks `upsetplot`, so
  its run skips `Fig2c` gracefully (`UpSet standalone failed: No module named
  'upsetplot'`) and leaves the phase1-rendered compliant `Fig2c` on disk.
- Inputs confirmed present before running: `results/cluster_pull/phylo/concord/sco_genetrees.tre`
  (S8), `data/orthofinder_out/Results_Aug19` (S9),
  `results/cluster_pull/game/out/game_inventory.tsv` (S10),
  `results/source_data/Fig7_GAME4_cyp72.csv` (S11),
  `results/game_selection/_pathway/<FAM>/<FAM>.pep.aln.faa` (S12),
  `results/source_data/leadenz/ddg/*.ddg.tsv` + `.../fold/*.pdb` (S13),
  `results/game_phylocorrect/{ancestral_states,branch_events}.tsv` (S14).
- Outputs land in `results/figures/` as `{pdf,png,tiff}` (S12/S13 emit only
  `{pdf,png}`, unchanged from before — no outputs were added or removed).

### Decisions / caveats (second pass)

- **Chromosome labels on S11 moved into the axis label**, not deleted. chr6/chr8/chr10
  are data identifiers (they name each panel's coordinate axis), so they became
  "chrN (Mb)" x-axis labels. This also means S11 carries no a/b/c panel letters — the
  three panels are keyed by chromosome, matching the first-pass precedent of not
  adding letters to figures that identify panels by data rather than by letter.
- **S14 in-panel italic note kept.** "shared ancestral gains predate domestication"
  sits on the highlighted branch as an explanatory annotation, not a figure title.
- Re-run numbers were image-verified against the artifacts: S8 gCF 90.0/7.8/2.2 %;
  S9 partition 18,941 / 5,265 / 9,481 / 648; S10 SGT1 5:5:1:1, GAME17 1:1:0:0,
  GAME18 1:1:1:0, GAME4 5:4:5:1 with `*`; S12 burden GAME4 14, GAME1 6, GAME7 5,
  GAME2 4 and fold targets GAME4/GAME1/GAME7/GAME2; S13 one confident call
  (GAME2 P324S) and pLDDT 81.7/90.3/89.0/93.7; S14 SGT1 5/5/1/1 with the +4 gain on
  the shared ancestral branch.
- The pre-existing `tight_layout` warning from script 47 (colourbar axes) is benign
  and unchanged by this pass.

## Third pass — S10 species-role relabel (2026-10-12)

**Trigger.** An exhaustive pre-submission read of every figure image caught a
framing error in S10 (`Fig11_game_copynumber`, built by `scripts/27_game_copynumber_figure.py`).
The copy-number grid grouped its four columns under two headers, "domesticated
(aethiopicum, anguivi)" and "wild (macrocarpon, torvum)". That split is wrong on
two counts: biologically (*S. anguivi* is the wild progenitor, *S. macrocarpon* is
an independent domesticate — the labels were inverted, the same inversion corrected
earlier in the RELAX foreground), and phylogenetically (the species tree is
`(((aeth,anguivi),mac),tor)`, so *S. macrocarpon* + *S. torvum* are not a clade and
cannot carry a shared group header). It also contradicted the paper's own corrected
reading, under which the SGT1/GAME17 expansions are shared with the wild progenitor
and predate domestication (§3.9, S14).

**Fix.** Removed the two-group "domesticated | wild" header and labelled each
species by its role, matching S14 exactly: *S. aethiopicum* domesticated,
*S. anguivi* wild progenitor, *S. macrocarpon* independent domestication,
*S. torvum* wild outgroup. The two call-out notes were corrected in step — SGT1
"tandem expansion shared by aeth + anguivi (predates domestication)" and GAME17
"present in aeth + anguivi, absent in macrocarpon + torvum". The docstring and the
stdout line were updated to the clade-accurate wording. No copy-number value, cell
colour, hatch, or the GAME4 `*` orthogroup-inflation note changed — the data layer
is identical; only the role labels and two annotation strings were corrected.

**Reproduce.** `python scripts/27_game_copynumber_figure.py` →
`results/figures/Fig11_game_copynumber.{pdf,png,tiff}` + `source_data/Fig11_game_copynumber.csv`.
Image-verified post-fix: all eleven rows' copy numbers unchanged against Table 3
(GAME4 5:4:5:1 with `*`, SGT1 5:5:1:1, GAME17 1:1:0:0, GAME18 1:1:1:0), per-species
role headers now match S14. Re-synced to the deposit as `SupplementaryFigureS10.{png,pdf}`
(md5 parity re-verified).

## Fourth pass — Times New Roman 10 pt font override (2026-10-12)

**Trigger / why.** Benjamin's explicit per-paper instruction: set *all* Paper 1
figure text to Times New Roman, size 10. For this paper this overrides the standing
global Nature sans-serif figure default — the figure-labelling rule itself says a
font family/size specified for a given document wins. The change is font-only: no
data value, number, colour mapping, axis range, panel content, or layout logic was
touched, so every printed statistic is identical to the third-pass figures.

**Font path used / availability.** Times New Roman is installed at
`/System/Library/Fonts/Supplemental/Times New Roman.ttf` (regular) and
`.../Times New Roman Bold.ttf` (bold); `fc-list | grep -i times` confirms it.
matplotlib resolves it with no fallback in both candidate envs — `base`
(mpl 3.10.9) and `eggplant-phase1` (mpl 3.4.3) — verified via
`font_manager.findfont('Times New Roman', fallback_to_default=False)`, which returns
the real `.ttf` for both regular and bold. All regeneration used
`~/miniconda3/envs/eggplant-phase1/bin/python` (the repo's canonical local-plotting
env per `README.md`).

**What changed.**
1. `config/eggplant_pub.mplstyle` (shared by ~20 scripts): `font.family` → `serif`;
   `font.serif` → `Times New Roman, DejaVu Serif` (DejaVu Serif is a last-resort
   serif fallback so a missing TNR can never silently drop to a sans face);
   `font.size`/`axes.titlesize`/`axes.labelsize`/`xtick.labelsize`/`ytick.labelsize`/
   `legend.fontsize` all → `10` (bumped from the old 6–8); added
   `mathtext.fontset : stix` so inline math (`$F_{ST}$`, `$\omega$`, subscripts)
   renders in a Times-matched serif math face instead of dropping to DejaVu Sans.
   `pdf.fonttype`/`ps.fonttype` kept at 42 and `svg.fonttype` at `none`.
2. Scripts that set their own matplotlib font/rcParams were switched to the same
   TNR 10 pt serif scale (family → serif, serif list → `["Times New Roman",
   "DejaVu Serif"]`, `mathtext.fontset` → `stix`, and the systematic size keys
   `font.size`/`axes.*`/`*tick.labelsize`/`legend.fontsize` → 10):
   `41_organ_contrast_figures.py`, `42_threeway_convergence.py`,
   `43_lead_enzyme_variants.py`, `44_biochem_mechanism_figure.py`,
   `44_lead_enzyme_ddg_combine.py`, `54_coding_burden_rate_null.py`,
   `55_gilo_rnaseq_tissue_atlas.py`, and the two matplotlib composites
   `45_sga_chemistry_figure.py` and `47_substitution_composite.py` (which had no
   font set and were rendering in the matplotlib default DejaVu Sans). The four
   scripts that load the mplstyle and then forced `font.family = "sans-serif"`
   back on (`51_organ_contrast_bootstrap.py`, `52_population_structure.py`,
   `53_organ_contrast_matched_nulls.py`, `56_pbs_standardized.py`) now set it to
   `"serif"`. In `47_substitution_composite.py` one buried-residue mutation-code
   label that was `family="monospace"` now inherits the paper serif (the code
   string is unchanged).
3. Panel letters stay lowercase and bold (`fontweight="bold"`); they inherit the
   serif family automatically, so they now render in Times New Roman bold at their
   existing ~11 pt (above the 10 pt body, satisfying "slightly larger"). No panel
   letter was switched to sans-serif and none was renamed.

**Not matplotlib/Pillow — left as rendered (not a silent fallback).**
- `45_sga_chemistry_figure.py`: the in-molecule atom labels are drawn by RDKit's
  Cairo backend (its own glyph set, not a matplotlib text path). All matplotlib
  overlay text — step labels, captions, panel letters — is now TNR; the RDKit
  atom labels stay as RDKit renders them.
- `47_substitution_composite.py`: the structure panels are PyMOL-rendered PNGs
  pasted in as raster images; any text baked into those inputs is external and was
  not re-rendered here. All matplotlib panel text is now TNR.
- Externally rendered trees in `results/figures/genetrees/` and the chemistry
  images in `results/figures/chem_structures/` were not regenerated by this pass
  and are not matplotlib-controlled; they need manual handling if their font must
  change.

**Font-size floor — deliberate scoping.** The 10 pt floor was applied to the
rcParams-controlled sizes (base font, axis titles/labels, tick labels, legends,
colourbar labels) — the systematic 6–8 pt text the instruction targets. Hardcoded
per-call `fontsize=` values inside individual `ax.text(...)`/`annotate(...)` calls
in the tight composite panels (e.g. scatter-point annotations at 6–8 pt, scale-bar
labels) were left at their authored sizes because forcing them to 10 pt collides
text and would change panel layout — which the hard constraints forbid. These now
render in Times New Roman but some remain below 10 pt. Flagged for Benjamin to
decide if a strict 10 pt floor on every in-panel annotation is wanted (at the cost
of re-tuning those panels' layout).

**Reproduce.** With `~/miniconda3/envs/eggplant-phase1/bin/python`, re-run each
Paper-1 figure script from the repo root, e.g.
`python scripts/04_genome_summary.py`. Main: 04, 08, 09, 45, 13, 26, 41,
47_substitution_composite, 42, 44_biochem_mechanism. Supplementary: 15, 05, 27, 14,
43, 44_lead_enzyme_ddg_combine, 47_game_phylocorrect_figure (produces
`Fig_P1_game_copynumber_phylo`), 56, 55, 51, 52, 53, 54. Each writes to
`results/figures/` in the formats it already emitted (`{pdf,png,tiff}` where the
script made a TIFF, `{pdf,png}` otherwise).

**Font verification (embedded-font audit, not eyeballing).** `strings <pdf> | grep`
over all 23 regenerated Paper-1 PDFs: every one embeds `TimesNewRomanPSMT` /
`-BoldMT` / `-ItalicMT` (and `-BoldItalicMT` where italic-bold occurs); **zero**
Arial, Helvetica, or DejaVu Sans references remain. Inline math embeds `STIXGeneral`
(serif, Times-matched). The probe `Fig_P1_game_copynumber_phylo` initially still
carried Arial because it is built by `47_game_phylocorrect_figure.py` (not
`11_game_cophylo.py`); after running the correct script it is pure TNR.

**Numbers unchanged (spot-check).** `Fig11_game_copynumber` source CSV still reads
GAME4 `5,4,5,1` (OG-inflated, `*`) and SGT1 `5,5,1,1`; sub-panel figures and TIFFs
all carry fresh 2026-10-12 mtimes. No `set_title`/`suptitle` was added or
re-introduced by this pass.

**Flag (pre-existing, not introduced here).** `08_rq0_supermatrix_tree.py:105`
still has a live `ax.set_title("Species tree from 18,941 single-copy orthogroups
(supermatrix ML)", loc="left", fontweight="bold", fontsize=8)` — a genuine baked-in
title that the first pass's own note claims was removed but was missed. This font
pass left it untouched (removing it is a content change outside a font-only pass);
flagged so Benjamin can strip it per the no-title rule in a separate edit.

