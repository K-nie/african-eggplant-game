# Phase 1b — pangenome turnover extension (25-species SolPanGenomics)

**What this is / the question.** The powered extension of the Phase-1b pathway-gene-turnover analysis
(previously descriptive, n=4 taxa). Does the GAME/SGT steroidal-glycoalkaloid (SGA) pathway show a
"conserved biosynthetic core, duplicating/turning-over tailoring periphery" pattern when measured across
the full *Solanum* pangenome? Plus two pathway-level questions the manuscript asks directly: where GAME25
is present/absent across the pangenome, and how the GAME8 25R/25S loop (the Δ5-unsaturation determinant)
is distributed across species relative to published SGA chemistry.

**Headline, up front — what is RELIABLE and what is NOT (read this first).**
- **Reliable:** (1) the 25-species ML species tree; (2) the tree-verified copy-number method, *validated*
  against the Phase-1 synteny-anchored counts for the 4 study genomes (13/17 families exact); (3) the
  copy-number matrix for the 12 single-copy / clean-array families; (4) the GAME8 25R/25S loop distribution.
- **NOT reliable from this automated pass (reported qualitatively; flagged for dedicated curation):** the
  copy number of the paralog-dense array families — **GAME31, E8, GAME17, GAME18** (2-ODD / decorating-GT
  superfamilies), **GAME8** (adjacent 061023 paralog + torvum 25S-like cluster), and **GAME25**
  presence/absence (SDR paralog swarm — the automated clade hits exactly the best-hit trap Phase-1 warned
  about and wrongly scores GAME25 "present" in the eggplant clade, which is a known clean deletion).
- **Consequence for the turnover test:** on the reliably-callable families the core-vs-periphery
  permutation test is **non-significant and direction-unstable**, because the families that actually carry
  the turnover signal (the detox arrays) are the ones that need curation and are excluded. This is an
  honest negative on *this automated pass*, NOT a refutation of the hypothesis. See "Turnover" below.

---

## Inputs
- **SolPanGenomics annotations**, 25 genomes (Lippman lab; *Solanum pan-genetics reveals paralogues as
  contingencies in crop engineering*, Nature 2025, s41586-025-08619-6; source
  `cshl-lippmanlab.s3.amazonaws.com/SolPanGenomics/`). Downloaded tarballs:
  `data/pangenome_genomes/*.genome_annotation.gz` (gitignored; 25 files, 12 GB, verified 0 failures —
  `download_progress.log`). Each tarball = genome FASTA + `_genes.gff3` + `_cds.fasta` + `_proteins.fasta`
  + TE gff. Species (25): Phygri1.3 (*Physalis grisea*, outgroup), Sabutiloides, Saethiopicum\*, Samericanum,
  Sanguivi\*, Scandidum, Scitrullifolium, Scleistogamum, Setuberosum (potato), Sgiganteum, Shavanense,
  Sinsanum (wild *melongena*), Slinnaeanum, SlycopersicumM82 (tomato), Smacrocarpon\*, Smammosum,
  SmuricatumHap1/Hap2 (pepino), Sprinophyllum, Spseudolulo, Squitoense, Srobustum, Sstramoniifolium,
  Storvum\*, Sviolaceum. (\* = the 4 study genomes; they are in the pangenome set with identical gene IDs
  and sequences, which makes them the built-in validation control.)
- Extracted gene-level proteomes (longest isoform/gene): `data/pangenome_genomes/longest/*.faa` (gitignored).
- Resolved reference proteins: `data/pathway_refs/pathway_queries.faa` (SlGAME8-25S, SmGAME8-25R, SlGAME31,
  SmGAME31; Jozwiak 2025, Cárdenas 2019) and `results/phase1_anchor/GAME25_ref.faa` (GAME25 = yfe37 /
  UniProt A0A3Q7F0H4).
- Phase-1 resolved per-family ortholog IDs + copy numbers (the validation target):
  `results/tables/Table_PG1_pathway_ortholog_map.tsv` and `results/phase1b_turnover/Table_P1b_turnover_tomato_rooted.tsv`.

## Tool versions (pinned)
DIAMOND 2.1.10 · MAFFT v7.526 · FastTree 2.2.0 (double precision, `-lg`) · IQ-TREE 3.0.1 · env
`eggplant-phase1` (Biopython 1.88). Run 2026-11-14.

## Method & exact commands
All scripts under `scripts/phase1b_pangenome/`. Helpers (`pg_common.py`): extract longest-isoform gene-level
proteomes; build combined all-species DIAMOND DB (`data/pangenome_genomes/all25.dmnd`, tips = `species__gene`).

1. **Species tree** (`sptree.treefile` → `pangenome_species_tree.nwk`). Universal single-copy orthologs
   selected from tomato (single-copy by self-DIAMOND; 822 universal-single-copy candidates present once in
   all 25 species at pident≥55/cov≥0.6, unambiguous 2nd hit); **120** markers aligned (MAFFT `--auto`),
   trimmed (≤50% gaps/column), concatenated to a **69,348-aa** supermatrix (8,897 parsimony-informative),
   IQ-TREE3 **LG+G4** (α=0.398), **1000 UFBoot**, rooted on *Physalis grisea*.
   - **Support:** all 22 internal nodes **UFBoot ≥ 98** (min 98).
   - **Validation:** restricted to {aeth,ang,mac,tor} the tree induces **(((aeth,ang),mac),tor)** —
     exactly the RQ0 supermatrix topology — and recovers a monophyletic spiny (Leptostemonum) clade.
2. **Copy number per family × species** (`pg_copynumber.py` → `copynumber_matrix.tsv`). Per family:
   DIAMOND-capture homologs (anchor = the resolved study-genome ortholog proteins; pident≥50, cov≥0.6,
   top 220 by bitscore → bounded tree), add reciprocal-best-hit ortholog seeds from reference species spread
   across the tree (tomato, potato, Physalis, Squitoense, Smammosum) so the clade spans the full ortholog
   lineage (not just the eggplant subclade), MAFFT `--auto` + FastTree `-lg`, midpoint-root, take the **MRCA
   clade of the ortholog seeds**, count each species' genes in that clade (known paralogs excluded).
   - **Validation (study genomes vs Phase-1 resolved): 13/17 exact.** OK: GAME1, GAME2, GAME4 (2/2/2/1,
     ancient chr8+chr10 duplication recovered with both anchors), GAME7 (1/1/1/0), GAME11, GAME12, GAME8\*,
     GAME17, GAME18, GAME15, SGT1 (5/5/1/1 array recovered), SGT2, SGT3. GAME2 even recovered the torvum
     duplication (1/1/1/2) automatically.
   - **Mismatches (±1 in one study genome, or structural):** GAME6 (mac dup missed, got 1 vs 2),
     GAME9_ERF (tor dup missed, 1 vs 2), GAME31 (mac 5 vs 4), GAME8 (the reference-seed broadens the clade
     into the torvum 25S-like paralog cluster → tor 4 vs 1). GAME8 + the four array families are therefore
     flagged `reliable=no` in the matrix.
3. **Turnover** (`pg_sankoff.py` → `turnover_results.txt`). Ordered Sankoff parsimony (cost |i−j|) on the
   25-taxon tree = minimum single-copy gain/loss steps reconciling the observed counts. Per-class means and
   an **exact permutation test** (enumerate all label assignments) for periphery-vs-core and sterolGT-vs-core.
   Run on the **reliable families only** (`reliable=yes`).
4. **GAME25 presence** (`pg_game25.py` → `game25_presence.json`). DIAMOND yfe37 vs 25 proteomes, SDR tree,
   clade anchored on tomato+potato chr3 GAME25 vs the chr1 SDR paralog. **Result UNRELIABLE** — the SDR
   family is too paralog-dense; the clade scores GAME25 "present" everywhere incl. the eggplant clade (a
   known clean deletion). Kept only as the demonstration that the **syntenic** approach (conserved chr3
   interval between flankers Solyc03g095960/095973 + tblastn on the interval, per Phase-1) is required at
   pangenome scale. Do NOT read `game25_presence.json` as a presence call.
5. **GAME8 25R/25S loop** (`pg_game8_loop.py` → `game8_25R25S_results.txt`). Align each species' GAME8-type
   genes to SmGAME8-25R + SlGAME8-25S, score the 12-aa 25R-diagnostic loop `SRNEQNPSKTGR` (Jozwiak 2025);
   per species = max loop occupancy across copies. Reference calibration: SmGAME8-25R 12/12, SlGAME8-25S 1/12.

## Outputs
- `pangenome_species_tree.nwk` (+ `.iqtree`, `sptree_supermatrix.faa`) — the 25-taxon ML species tree.
- `copynumber_matrix.tsv` — gene × 25 species copy number, with `class` and `reliable` columns.
- `ortholog_members.json` — the ortholog-clade gene IDs per family per species (provenance for the counts).
- `turnover_results.txt` — per-gene Sankoff turnover + class means + permutation p-values (reliable set).
- `game8_25R25S_results.txt` / `.json` — per-species 25R/25S loop call.
- `game25_presence.json` — UNRELIABLE (see step 4); retained as the trap demonstration only.

## Results

### Species tree
25-taxon ML tree, all nodes UFBoot ≥ 98, Physalis-rooted, spiny clade monophyletic, induced 4-taxon subtree
= RQ0. This is the frame for the Sankoff turnover.

### Copy-number turnover (reliable families only; n=12)
Per-gene Sankoff turnover (single-copy gain/loss steps over 25 taxa): GAME4 **9**, GAME11 **7**, GAME2 4,
GAME7 4, GAME12 4, SGT1 **4**, GAME1 1, SGT2 1, GAME9_ERF 1, GAME6 0, GAME15 0, SGT3 0.
- **Class means:** core 4.14 (n=7) · periphery[reg+scaffold] 0.50 (n=2) · sterolGT 1.67 (n=3).
- **Permutation (exact):** periphery vs core diff −3.64, **p=0.25**; sterolGT vs core diff −2.48, **p=0.32**.
  **Non-significant, and the direction is opposite to the Phase-1 descriptive result.**
- **Why this is a limited result, not a finding:** (a) the high-turnover periphery arrays that carried the
  Phase-1 signal (GAME31, E8, GAME17, GAME18) and the GAME25 clade-level loss are all in the
  `reliable=no` set and excluded, so the "periphery" here is just two conserved single-copy genes;
  (b) the elevated *core* turnover is driven by GAME4 (9) and GAME11 (7), whose counts vary across the
  21 non-study species I could not individually validate and may include P450/2-ODD over-capture
  (e.g. GAME11 = 5 in S. havanense). **The one reliable positive turnover observation is SGT1** — a clean,
  validated **lineage-specific tandem expansion to 5 copies in the African-eggplant lineage (aeth + ang)**,
  single-copy in all other 23 species. A publication-grade per-class turnover test needs the dedicated
  per-family synteny-anchored gene-tree curation of the array families (next step; see below).

### GAME8 25R/25S loop across the pangenome (reliable)
**22/25 species are 25R (have the loop); 3 are 25S (loop absent).**
- **25R (loop 12/12):** the entire spiny clade incl. the African-eggplant group (aeth, ang, mac, tor,
  insanum, violaceum, linnaeanum, giganteum, …) and the New World Lasiocarpa/Acanthophora species, **and
  both outgroups** Physalis grisea + S. abutiloides → **25R is the ancestral Solanum state.**
- **25S (loop absent, 1/12):** **SlycopersicumM82 (tomato)** and **Setuberosum (potato)** — matching their
  published saturated-SGA chemistry (α-tomatine / α-chaconine, 25S) — plus **S. havanense** (tentative:
  possible independent loss, or a GAME8 ortholog-capture artifact given the family's paralog density).
- **Chemistry concordance:** 25R = Δ5-unsaturated solasodine/SGA-type products (the spiny + eggplant clade);
  25S = saturated tomatine-type (tomato/potato). The loop loss maps to the non-spiny tomato+potato lineage.

### GAME25 (pangenome presence — RESOLVED by synteny, 2026-11-14; doc 34)
The automated SDR-clade pass (`pg_game25.py`) is unreliable (paralog trap) and is retained only as the
trap demonstration. The **syntenic scan** (`pg_game25_synteny.py`, doc 34) resolves it cleanly across all 25
species: flanker interval (Solyc03g095960..095973) + tblastn of the 260-aa GAME25 + interval N-content.
- **Present, full-length, in the syntenic interval: only tomato (100 % id) and potato (92 % id).**
- **Absent in all 23 others** — whole eggplant/spiny clade + outgroups — with **N-content = 0** (real
  deletions, no assembly gap, no fragment). Dispersed SDR paralogs sit off-block in Physalis (chr8),
  S. muricatum (chr1), S. stramoniifolium (chr12).
- **vs chemistry** (`Table_GAME25_synteny_vs_chemistry.tsv`): GAME25-present tomato = saturated tomatine;
  the GAME25-absent clade = Δ5-unsaturated solasodine (25R). Exception: **potato keeps full-length GAME25
  yet makes Δ5 solanidine** → presence is necessary-not-sufficient. GAME8 25R/25S vs chirality in
  `Table_GAME8_25R25S_vs_chirality.tsv`. Chemistry compilation + split [V]/[G]/[NR] confidence in
  `Table_pangenome_chemistry.tsv` (only [V]-both species used for the claim; potato Δ5 retention source =
  Sonawane 2018 PNAS — GAME25 active but downstream saturation steps missing).
- **History (Dollo + Sankoff on the 25-species tree; doc 35, `pg_game25_history.py`):** ortholog-verified
  presence = tomato + potato + **S. muricatum (pepino, chr1 translocation, tree-verified)**; Physalis chr8 is
  a paralog. Both methods give root = ABSENT and a **single GAIN on the (tomato+potato+pepino) stem, 0 losses**
  — so in this sampling the eggplant/spiny-clade absence is **ancestral, NOT a loss**. Polarity depends on
  outgroup sampling (Physalis, the only outgroup, lacks GAME25). Phase 1b turnover table footnoted accordingly.

## A1 tissue-label gate + metadata follow-up (pangenome EXPRESSION phase; docs 35/36)

**Question.** The pangenome RNA-seq libraries (SolPanGenomics TPM matrices) are unlabelled in the matrix
headers; A2–A4 need per-organ expression, so Gate A1 assigns and validates each library's organ.

**Inputs.** `data/pangenome_expression/*_TPM_counts.csv` (24 species); `a1a_tissue_inference.json` (A1a
marker-gene inference); **SRA runinfo for BioProject PRJNA1073673** → `prjna1073673_runinfo.csv` (237 RNA-Seq
runs; pulled via NCBI eutils, UniProt/eutils release 2026_04, 2026-11-14).

**Method / commands.**
- A1a marker inference: `pg_a1a_tissue_inference.py` (pandas 2.3.3, scipy 1.15.2, sklearn 1.7.2; env
  `eggplant-phase1`). Organ = argmax marker-set z (z≥1.0, gap≥0.5), else ambiguous; silhouette/ARI validation.
- Metadata labels (preregistration **deviation D1**, doc 35): `pg_a1_metadata_labels.py` (python3 stdlib).
  Parse the organ token from each run's SRA **LibraryName** (apex/cotyledon/hypocotyl/flower/leaf), map TPM
  column → run on the shared (series-tag, replicate, S-number) key, and take coverage = metadata OR confident
  inference. **Pre-registered 70% threshold unchanged.**
  `python3 scripts/phase1b_pangenome/pg_a1_metadata_labels.py results/phase1b_pangenome/prjna1073673_runinfo.csv`

**Outputs.** `prjna1073673_runinfo.csv` (SRA provenance) · `Table_A1a_library_perlibrary.tsv` (per library:
metadata_organ, inferred, label_source) · `a1_metadata_labels.json` · `Table_A1a_library_tissue.tsv`
(per-species summary, now with n_metadata/n_inferred/n_none/n_union/coverage + metadata organ composition).

**Result / verdict.** A1a alone = RESTRICTED (101/216 = 47 % labelled; clustering thresholds met; doc 36).
**Metadata-augmented = PASS: union coverage 196/216 = 90.7 %** (metadata 83.8 %; agreement with inference
90.9 %). **Key caveat for A2–A4: the atlas has NO fruit and NO root tissue in any species** — it is a
seedling(apex/cotyledon/hypocotyl)+true-leaf+flower atlas, so A2 is supportable only as a
leaf/photosynthetic-vs-flower-vs-hypocotyl contrast, NOT the manuscript's fruit-vs-leaf / SGA-accumulation
framing. **Stopped at the gate; no A2–A4 test run.** Full follow-up record in doc 36.

## Key decisions, caveats, next steps (what a reviewer will ask)
- **Species tree inferred from data** (120 universal single-copy orthologs), not adopted from a figure, and
  cross-checked against RQ0 — defensible and self-contained; the published Nature-2025 topology is the
  external cross-reference.
- **The automated tree-clade copy-number method is validated only against the 4 study genomes.** It is
  reliable for single-copy families and the clean SGT1 tandem array; it is NOT reliable for the paralog-dense
  2-ODD/GT/SDR array families (GAME31, E8, GAME17, GAME18, GAME25, GAME8). Those are flagged, reported
  qualitatively, and excluded from the quantitative turnover.
- **Next step for a publication-grade turnover test:** per-family, synteny-anchored (MCScanX / flanking-gene)
  + gene-tree ortholog calling across all 25 species for the array families (and the GAME25 syntenic scan),
  or a full OrthoFinder/CAFE birth–death run on the 25 proteomes. Until then the turnover test is scoped to
  the single-copy families and is non-significant; SGT1's African-eggplant-lineage expansion is the one
  clean, validated turnover event.

## 2026-12-07: multi-identifier fix of the label audit (S23–S27, Fig 9)
See `README_label_audit_fix.md`: the fix, the recovered provenance of every input, chains A (reproduces the
published package), B (fix only), C (paper numbers) and the platform check, with old and new values side by side.
