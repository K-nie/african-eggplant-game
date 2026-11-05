# NLR codon-level selection on the LRR recognition surface (RQ5)

**Status: complete (Stage C stats hardened 2026-09-13).** All three stages ran
end to end. Stage A
(local A1/A2/A4 + cluster HyPhy A3) produced MEME + FUBAR for all 51 clades
(`selected_sites.tsv`: 2,214 diversifying-selection codons, 440 MEME∩FUBAR
concordant). Stage B folded one representative per clade — **51/51 AlphaFold2
structures, 0 held/failed** (mean pLDDT 78.7, range 70.2–85.3; every fold ≥ 70).
Stage C mapped every selected codon onto its structure and tested LRR-surface
enrichment. Because per-column tests within a clade are pseudoreplicated, the
honest unit of inference is the clade (N = 51). Diversifying-selection codons
are enriched on the LRR-exposed surface across the receptor family: the
per-clade log-odds are consistently positive (**T3 median per-clade OR = 1.62,
Wilcoxon signed-rank p = 1.2×10⁻⁷, 44/50 non-degenerate clades positive**; 7/49
clades individually significant after BH; CMH effect size OR = 1.63) — the
coevolutionary arms-race pattern RQ5 set out to test.

**Question (RQ5).** Does diversifying selection in the NLR immune receptors
concentrate on the LRR recognition surface — the part of the receptor that binds
pathogen effectors? RQ4 showed NLRs carry ~43% higher πN/πS than matched
controls ([10](10_nlr_load_metric.md)); RQ5 asks *where* on the receptor that
elevated nonsynonymous diversity sits. If the selected codons cluster on the
solvent-exposed LRR β-sheet (the effector-contact surface), the signal is the
classic coevolutionary arms-race pattern rather than diffuse relaxed constraint.

**Design in one line.** Cut the NB-ARC gene tree into alignable subfamily
clades → per clade, build a full-length codon alignment and run MEME + FUBAR to
find diversifying-selection codons → fold one representative per clade with
AlphaFold → map the selected codons onto the structure and test whether they
concentrate on the LRR surface.

---

## Stage A — clades, sequences, site scan (local + cluster)

### A1. Cut the NB-ARC tree into clades — `scripts/34_nlr_clades.py`
The whole 1,460-tip NLR set cannot be aligned as one codon matrix: the LRR is
unalignable across distant subfamilies. So we partition the existing NB-ARC gene
tree into subfamily clades of tractable, alignable size.

- **Input:** `../../results/cluster_pull/nlr/tree/nlr_nbarc.treefile` (1,460
  tips = species__gene), `../../results/cluster_pull/nlr/tree/nlr_tip_meta.tsv`
  (tip → species, gene, class).
- **Method:** midpoint-root, then a size-bounded greedy decomposition — split any
  subtree with > `MAX_CLADE` (60) leaves into its children; emit each frontier
  subtree with ≥ `MIN_CLADE` (6) leaves as a clade. Per clade record tip count,
  per-species composition, and the maximum within-clade patristic distance as an
  alignability QC flag. All four species kept (macrocarpon as divergence
  outgroup where present).
- **Command:** `python scripts/34_nlr_clades.py`
- **Output:** `../../config/nlr_clades.tsv` (one row per clade).
- **Result:** 1,460 tips → **51 clades** (1,362 tips in clades; 98 tips in
  sub-floor singletons/pairs set aside, not analysed). Clade size min 6 / median
  24 / max 60. 50/51 clades have ≥ 2 species. Max-patristic median 0.62; one
  clade (NLRclade_018, n=36) flags high at 3.43 — noted as an alignability
  caveat, not dropped.

### A2. Per-clade full-length protein + CDS — `scripts/35_nlr_clade_seqs.py`
The NB-ARC tree only defines the clades; the site scan needs the **full-length**
codon alignment (the NB-ARC slice cannot see the LRR).

- **Input:** `../../config/nlr_clades.tsv`; per-species proteome/CDS FASTAs under
  `../../data/genomes/<species>/` (headers `>mRNA:<gene> …`).
- **Method:** for each clade member pull its protein + CDS, renamed to the tip
  label (species__gene) so protein-alignment and CDS names line up for pal2nal.
  **QC:** each CDS is translated and compared to its protein; members that
  disagree (internal stop, non-triplet length, mis-paired annotation — pal2nal
  would reject them) are dropped and logged. Clades below `MIN_KEEP` (4, HyPhy
  floor) after drops are skipped.
- **Command:** `python scripts/35_nlr_clade_seqs.py`
- **Output:** `../../results/nlr_selection/<clade>/<clade>.pep.faa` + `.cds.fna`;
  QC table `../../results/nlr_selection/clade_seq_qc.tsv`; clade manifest
  `../../results/nlr_selection/clades.txt`.
- **Result:** all **51 clades emitted** (none fall below the floor); 1,250 of
  1,362 members kept, **112 (8.2%) dropped** in QC — all `cds_prot_mismatch`,
  overwhelmingly internal-stop (pseudogenised NLRs), i.e. genuine biology, not
  over-strict filtering (spot-checked: `Solaet3_06g000950.1` head+tail match but
  carries an internal stop).

### A3. Site-level selection scan — `cluster/nlr_selection.sh` + `.sub`
- **Per-clade pipeline:** MAFFT `--auto` protein alignment → trimAl `-automated1`
  (trimmed protein, for the tree) → trimAl `-backtrans` (**same** columns
  back-translated onto CDS = frame-correct codon alignment) → IQ-TREE (MFP +
  UFBoot) clade tree → HyPhy **MEME** (episodic, per-site) + **FUBAR** (pervasive,
  per-site) on the codon alignment.
- **Why trimAl `-backtrans`, not "trim then pal2nal":** pal2nal needs each
  ungapped protein to translate exactly to its CDS, which a pre-pal2nal trim
  breaks. Selecting columns on the protein alignment and back-translating the
  same columns keeps the frame. Falls back to pal2nal on the untrimmed alignment
  (the GAME-scan route) if `-backtrans` errors.
- **Validation:** the full pipeline was run **locally end-to-end on one clade**
  (NLRclade_038, 6 seqs) before authoring the cluster job — MAFFT→trimAl
  `-backtrans` (codon width 2463 = 3×821 trimmed-protein, frame confirmed)
  →IQ-TREE→MEME→FUBAR all produced valid output. This is a plumbing check, not a
  result.
- **Submit:** `condor_submit cluster/nlr_selection.sub` (queues all 51 clades
  from `nlr/selection/clades.txt`).
- **Output (per clade, on cluster):** `<clade>.MEME.json` and
  `<clade>.codon.fasta.FUBAR.json` (HyPhy names the FUBAR output after the input
  alignment, hence the `.codon.fasta` infix) under `nlr/selection/<clade>/`,
  alongside the `<clade>.codon.fasta` codon alignment and `iqtree/<clade>.treefile`.
  Pulled home to `results/nlr_selection/<clade>/` via rsync.
- **Result (executed 2026-09-12, all 51 clades succeeded, 0 held/failed):** MEME
  51/51 + FUBAR 51/51 JSON produced. Total 47,256 codon columns scanned across
  the 51 clade alignments; per-clade tree + codon alignment + both site scans
  landed for every clade. Downstream parse in A4.

### A4. Selected-site table — `scripts/36_nlr_selected_sites.py`
Flattens the MEME + FUBAR JSON into a tidy per-site table.

- **Site calls (HyPhy-standard):** MEME episodic if p-value < **0.05** (MLE row
  index 6); FUBAR pervasive if Prob[α<β] > **0.9** (MLE row index 4). A site is
  "selected" if either flags it, "concordant" if both do. *Indices verified
  against a real HyPhy 2.5 run (the A3 smoke-test JSON).*
- **Command:** `python scripts/36_nlr_selected_sites.py`.
- **Output:** `../../results/nlr_selection/selected_sites.tsv` (one row per
  selected clade-site) + `clade_selection_summary.tsv` (per-clade counts).
- **FUBAR-name tolerance:** the parser's `find_json` accepts either the plain
  `<clade>.FUBAR.json` or HyPhy's alignment-named `<clade>.codon.fasta.FUBAR.json`
  (the form the cluster actually wrote), so no rename is needed on pull.
- **Result (all 51 clades parsed, 0 missing; 2026-09-12):** 47,256 codon columns
  scanned → **2,214 sites diversifying-selected** (MEME p<0.05 *or* FUBAR
  Prob[α<β]>0.9): 1,770 MEME-episodic, 884 FUBAR-pervasive, **440 concordant**
  (both). Every clade carries ≥1 selected site; the strongest is NLRclade_003
  (173/830 columns selected, 20.8%; 64 concordant), then NLRclade_005 (166/1,095,
  15.2%). Concordant fraction of all selected sites ≈20% — the conservative
  MEME∩FUBAR call is what Stage C's enrichment test leans on.
- **Note:** `aln_site` is a codon column of the clade's **trimmed** alignment —
  an alignment coordinate, not a residue index in any one gene. Stage C resolves
  it to the representative's residues. The parser was validated against the
  smoke-test JSON (821 sites, correctly flagged 2 MEME + 1 FUBAR on that toy
  clade) before the production parse.

---

## Stage B — one structure per clade (cluster, GPU) — **complete**

### Representative choice — `scripts/37_nlr_clade_reps.py`
One AlphaFold structure per clade is enough: members are homologous, so every
member's selected columns project onto the rep via the clade alignment.

- **Rule:** among members clearing a completeness bar (protein length ≥ 60% of
  the clade's longest member — never fold a fragment as a scaffold), prefer
  S. aethiopicum (focal in-repo genome, RQ4 coordinate anchor), else
  anguivi > torvum > macrocarpon; within the chosen species take the longest.
- **Command:** `python scripts/37_nlr_clade_reps.py`
- **Output:** `../../config/nlr_clade_reps.tsv`;
  `../../results/nlr_selection/alphafold/<clade>.fasta` (single-seq folding
  inputs).
- **Result:** 51 reps — **43 aethiopicum**, 8 fallback (7 torvum, 1 anguivi).
  Rep length min 648 / median 1162 / max 2246 aa (completeness guard moved two
  clades whose only aethiopicum member was a fragment to full-length fallbacks;
  no rep is a fragment).

### Folding job — `cluster/nlr_alphafold.sh` + `.sub`
ColabFold monomer fold per rep; keep top PDB + per-residue pLDDT + PAE. Stage C
keeps residues at **pLDDT ≥ 70** (and low PAE) for the surface mapping.
**Install confirmed on the HTCondor cluster (2026-09-12).** localColabFold at
`$HOME/localcolabfold/colabfold-conda`; AF2 weights present (5.3 GB,
`download_finished.txt`); GPU nodes available (the GPU nodes). Two
environment facts baked into `nlr_alphafold.sh`:
- **libstdc++ fix (required):** the conda numpy extension needs
  `GLIBCXX_3.4.29`, newer than the node's `/lib64/libstdc++.so.6`, so the job
  prepends the conda lib dir to `LD_LIBRARY_PATH` (`$CB/lib`, which ships
  libstdc++.so.6.0.36). Without it `numpy.fft` fails to import and
  `colabfold_batch` dies on startup.
- **Remote MSA:** localColabFold uses the MMseqs2 server (`api.colabfold.com`),
  not a local database — the GPU exec node needs outbound HTTPS.
**Validation fold — passed (NLRclade_046, 648-aa torvum rep, 2026-09-12).**
ColabFold 1.6.2 on a the GPU nodes GPU: log confirms "Running on GPU" (jax sees the
device), the remote MMseqs2 MSA query ran SUBMIT→RUNNING→COMPLETE (exec node has
outbound reachability), and both the unrelaxed and amber-relaxed `rank_001` PDBs
were written (so `--amber --use-gpu-relax` also works). ~4.5 min wall. Pulled to
`results/nlr_selection/alphafold/NLRclade_046/`.
**Full batch — done (cluster 143004, 50 clades + the NLRclade_046 validation =
51/51; 2026-09-12).** Per-clade log dirs are pre-created (HTCondor does not make
log parents). The fold call is `colabfold_batch --num-models 3 --num-recycle 3
--rank plddt --amber --use-gpu-relax`. Throughput was set by cluster-wide GPU
contention, not by our jobs — the batch drained over several hours as slots on
the GPU nodes freed up (typically 1 of our jobs running at a time under
~500 idle jobs cluster-wide), with **no held or failed folds and no
resubmissions needed**. The default MSA server is fair-use rate-limited (~few
thousand MSAs/day); 51 monomer queries sat well within it.
- **Result:** **51/51 reps folded.** Per-fold mean pLDDT **78.7** (min 70.2,
  max 85.3); **all 51 folds** clear the mean-pLDDT ≥ 70 bar, so no clade is
  dropped for global model quality (Stage C still filters *per residue* at
  pLDDT ≥ 70). Pulled home to `results/nlr_selection/alphafold/<clade>/`: the
  amber-relaxed `rank_001` PDB + the `scores_rank_001` JSON (per-residue pLDDT +
  PAE) per clade.

---

## Stage C — LRR-surface mapping + enrichment — `scripts/38_lrr_surface_map.py`
**Complete (2026-09-12).** Maps each diversifying-selected codon onto its clade's
AlphaFold model and tests whether selection concentrates on the LRR-exposed
recognition surface.

**Coordinate chain (the part that has to be exactly right).** Each MEME/FUBAR
`aln_site` is a column of the clade's *trimmed* codon alignment, not a residue
index. trimAl dropped columns, so the surviving rep codons are an ordered
*subsequence* of the rep's full-length protein — a naive gap-count would be
wrong. `trimmedcol_to_residue` translates the rep's non-gap trimmed codons and
walks them forward along the full protein (`<clade>.pep.faa`), recovering each
column's true residue number (1..N), which the ColabFold PDB numbers identically.

**LRR boundary — architecture, not Pfam.** Plant LRRs are too divergent for the
Pfam LRR HMMs (LRR_1/4/8) to annotate reliably (most reps return zero LRR hits),
so the LRR region is defined by NLR domain architecture: **everything C-terminal
of the NB-ARC domain end** (max envelope-end from the PF00931 `hmmsearch` domtbl).
Any Pfam LRR hits are parsed and reported as coverage confirmation, not used as
the boundary.

**Surface + confidence.** Per-residue relative solvent accessibility (rSASA) is
Biopython Shrake–Rupley SASA over the amber-relaxed model, normalised by the Tien
et al. 2013 theoretical maxASA; a residue is **exposed at rSASA ≥ 0.20** (the
conventional exposed/buried cut). pLDDT is read from the PDB B-factor and residues
are placed only at **pLDDT ≥ 70**. A site is "selected" if MEME **or** FUBAR flags
it (`--call either`, default; `concordant` = MEME∩FUBAR is available).

**Three nested 2×2 tests**, each among confidently-placed, mappable tested
columns: T1 regional (selected enriched in the LRR region vs the rest of the
receptor), T2 surface (*within* the LRR, selected enriched on the exposed face),
T3 combined (selected enriched on the LRR-exposed surface vs everything else).
The arms-race prediction is T1 and T2 — hence T3 — all positive.

*Inference respects the clade as the unit.* Per-column tests within one clade are
pseudoreplicated (thousands of correlated codons from one alignment), so the
pooled CMH p-value is anticonservative and is **not** the headline — for T3 it
underflows double precision. The primary test is therefore **clade-level**: one
Haldane-corrected (+0.5) log-odds-ratio per clade, then a two-sided Wilcoxon
signed-rank test on those per-clade effects (unit = clade, N = 51; degenerate
0/∞ clades excluded). We also report (i) a sign test / binomial on the fraction
of positive clades, (ii) the count of clades individually significant by
two-sided Fisher **after Benjamini–Hochberg** across clades with a binomial
enrichment test against the 5 % null, (iii) the CMH OR as a valid pooled
**effect size** (not its p), and (iv) a leave-one-clade-out CMH-OR range so no
single clade drives it. Per-clade Fisher is two-sided (primary); the one-sided
*greater* p is retained as the a-priori arms-race-direction column.

- **Command:** `python scripts/38_lrr_surface_map.py` (defaults
  `--call either --sasa 0.20 --plddt 70`; `--call concordant` = MEME∩FUBAR for
  the robustness check below).
- **Outputs:** `results/nlr_selection/lrr_surface_sites.tsv` (one row per mapped,
  confident tested column), `.../lrr_enrichment.tsv` (per-clade 2×2 + two-sided
  and one-sided Fisher OR/p for T1/T2/T3, plus an `# AGGREGATE` comment row per
  test carrying pooled two-sided p, CMH OR/p, LOO-CMH-OR range, and the
  clade-level median OR / signed-rank p / sign p / BH-significant count / binomial
  enrichment p), and `results/figures/Fig10_lrr_surface_enrichment.{pdf,png}`
  (Panel A: selected codons on the demo rep's architecture; Panel B: per-clade T3
  odds-ratio forest with the CMH pooled line).
- **Result (all 51 clades, 0 mapping failures):** **38,177** confidently-placed,
  mappable tested columns; **1,687** carry a MEME|FUBAR selection call. Of those
  selected residues **1,083 (64 %) fall in the LRR region** and **522 (31 %) on
  the LRR-exposed surface.** The clade-level signal strengthens across the nested
  tests, exactly as the arms-race prediction requires:
  - **T1 regional** — clade-level median OR **1.20**, signed-rank p = 0.058
    (31/50 clades positive), 4/44 BH-significant (binomial p = 0.18). Marginal
    on its own: the LRR *region* is large and includes buried core, diluting the
    signal. CMH effect-size OR 1.30 (LOO range 1.20–1.35).
  - **T2 within-LRR surface** — clade-level median OR **1.57**, signed-rank
    p = 2.9×10⁻⁵ (38/48 clades positive), binomial enrichment p = 9.2×10⁻⁵
    (0/47 survive BH individually — expected, given few selected codons per
    clade). CMH effect-size OR 1.57 (LOO range 1.53–1.63). Conditioning on the
    LRR, selection favours the exposed face.
  - **T3 LRR-exposed surface (headline)** — clade-level median OR **1.62**,
    two-sided Wilcoxon signed-rank **p = 1.2×10⁻⁷**, **44/50 clades positive**
    (sign test p = 3.2×10⁻⁸); **7/49 clades individually BH-significant**, binomial
    enrichment **p = 2.4×10⁻⁵** against the 5 % null. CMH pooled effect size
    OR **1.63** (LOO range 1.58–1.67 — no single clade drives it; pooled ≈ CMH,
    so no between-clade confounding).
  - **Robustness (`--call concordant`, MEME∩FUBAR only, 356 selected):** the T3
    effect *strengthens* under the stricter call — clade-level median OR **2.04**,
    signed-rank p = 3.8×10⁻⁵ (26/34 non-degenerate clades positive), CMH OR 1.94.
    Fewer clades qualify (rarer concordant sites), so per-clade BH significance
    drops, but the direction and magnitude hold.
  Diversifying selection in these receptors is not diffuse — clade after clade it
  concentrates on the solvent-exposed LRR effector-contact surface, the classic
  coevolutionary arms-race pattern.

### Supplementary display items — `scripts/39_supp_clade_overview.py`

Manuscript-facing packaging of the Stage C outputs (nothing recomputed):
- **Supplementary Data S1–S4** = frozen copies of `lrr_enrichment.tsv`,
  `clade_selection_summary.tsv`, `selected_sites.tsv`, and `lrr_surface_sites.tsv`
  under `results/supplementary/` with a manifest (`results/supplementary/README.md`).
- **Supplementary Figure S1** (`results/figures/FigS1_clade_fold_selection_overview.{pdf,png}`)
  — three per-clade panels sharing one clade order: (A) whole-model mean pLDDT,
  (B) fraction of codons under selection, (C) share of selected residues on the
  LRR-exposed surface. Build: `python scripts/39_supp_clade_overview.py`.
  - **pLDDT source note:** Panel A reads the **per-fold whole-model mean pLDDT**
    from each clade's ColabFold `scores_rank_001` JSON, reproducing the canonical
    **mean 78.7, range 70.2–85.3**. This differs from the mean pLDDT *over mapped
    testable columns* (which runs ~81–92, higher because mapped columns sit in the
    conserved, well-folded core/LRR rather than in disordered termini). The
    whole-model mean is the number cited in the manuscript and README.

---

## Pending gates — all cleared (2026-09-12)
1. ~~**Submit the Stage A3 HyPhy battery.**~~ **Done:** all 51 clades run, pulled,
   parsed → `selected_sites.tsv` (2,214 selected, 440 concordant).
2. ~~**Stage B AlphaFold.**~~ **Done:** 51/51 folded (cluster 143004), 0 held/
   failed, amber-relaxed `rank_001` PDBs + pLDDT/PAE JSON pulled home.
3. ~~**Stage C.**~~ **Done:** `scripts/38_lrr_surface_map.py` ran over all 51
   folds → `lrr_surface_sites.tsv`, `lrr_enrichment.tsv`, `Fig10`. LRR-exposed
   surface enrichment confirmed at the clade level (T3 median per-clade OR 1.62,
   signed-rank p = 1.2×10⁻⁷, 44/50 clades positive; CMH effect size 1.63).

## Tool versions
- **Local (Stage A1/A2/A4/B-prep + the A3 validation smoke-test):** python
  3.12.3, dendropy 5.0.8, biopython 1.81; and for the smoke-test only: MAFFT
  v7.526, trimAl (build v1.4-era), IQ-TREE 3.0.1, HyPhy 2.5.99.
- **Cluster (Stage A3 production, recorded 2026-09-12 from the exec env):**
  phylo_env — MAFFT **v7.525** (2024/Mar/13), trimAl **v1.5**, IQ-TREE **3.0.1**;
  selection_env — HYPHY **2.5.29 (MP)**, pal2nal.pl **v14**. (Envs live at
  `~/.conda/envs/phylo_env/bin` and `~/.conda/envs/selection_env/bin`.) These are
  the versions that produced the 51-clade MEME/FUBAR results — use them in
  Methods, not the local smoke-test versions above (MAFFT v7.526, HyPhy 2.5.99),
  which differ.
- **Cluster (Stage B, localColabFold, 2026-09-12):** ColabFold **1.6.2**
  (`colabfold_batch` from `~/localcolabfold/colabfold-conda`; python 3.10.21,
  numpy 2.2.6, jax 0.5.3), AlphaFold2-ptm weights v3 present; MMseqs2 MSA via
  remote `api.colabfold.com`.
- **Local (Stage C, script 38, 2026-09-12; stats hardened 2026-09-13):** python
  3.12.3, biopython 1.81 (`Bio.PDB` parser + `Bio.PDB.SASA.ShrakeRupley`), scipy
  1.17.1 (`fisher_exact`, `wilcoxon`, `binomtest`), statsmodels 0.14.6
  (`StratifiedTable` for the CMH pooled OR effect size; `multipletests` fdr_bh for
  per-clade BH), numpy 2.4.6, matplotlib 3.10.9. maxASA constants from Tien et al.
  2013 (PLoS ONE 8:e80635); LRR boundary from the PF00931 NB-ARC `hmmsearch`
  domtbl. Clade-level Haldane +0.5 log-OR is the inference unit; CMH p is reported
  but flagged anticonservative and never used as the headline.

## Caveats
- **Pseudoreplication of per-column tests.** Codons within one clade come from
  one correlated alignment, so per-column counts are not independent and the
  pooled CMH p-value is anticonservative (for T3 it underflows double precision).
  This is why inference is reported at the clade level (Wilcoxon signed-rank on
  per-clade log-ORs, N = 51) and the CMH is used only as a pooled effect size,
  never as the headline p. Tandem-array duplication within a clade could still
  correlate residues further, but the clade-level test already treats the whole
  clade as one observation, bounding that concern.
- **Alignment-noise sensitivity of MEME.** Site tests can over-call on
  gappy/misaligned columns; the trimAl `-automated1` codon alignment mitigates
  this, and MEME|FUBAR concordance is reported as the conservative call.
- **One clade (NLRclade_018) flags high max-patristic (3.43);** treat its site
  calls with extra caution (deep divergence → harder alignment).
- **Rep-based projection** assumes members are alignable to the rep across the
  LRR — true by construction within a clade, but selected columns that are gaps
  in the rep cannot be placed on its structure and are counted as unmappable.
- **Trimmed-alignment coordinates:** selected sites are columns of the trimmed
  codon alignment, so the site count depends on the trimming; the enrichment test
  is on the mapped residues, not raw column indices.
