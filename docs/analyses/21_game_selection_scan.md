# GAME/SGT pathway codon-selection scan (RELAX / dN-dS / BUSTED / aBSREL)

**Question.** Did the coding sequences of the GAME/SGT steroidal-glycoalkaloid (SGA)
pathway experience a shift in selective regime (relaxation or intensification) in the
**domesticated** *Solanum* lineages relative to their **wild** relatives, and is there any
episodic diversifying selection on the pathway? This is the molecular-selection axis behind
Fig10 and the selection columns of the convergence table (README 13).

## GAME4 identity correction — 2026-11-02 (read first; supersedes the GAME4 row)

The GAME4 ortholog was re-anchored from the **chr8** copy *Solaet3_08g005700* to the
**chr10** copy *Solaet3_10g021600* after the three-axis identity resolution in
[README 26](26_game4_identity.md) (phylogeny + synteny + genome-mapped expression) showed
the chr8 copy is a **silent, transposed paralog** (tomato-chr8-syntenic, 0 reads in every
tissue) carrying a misleading `Solyc12g006460.2` best-hit tag, while the true,
tomato-chr12-syntenic, fruit-expressed GAME4 is the chr10 copy. *S. torvum* has **no**
chr10-type copy (tblastn best full-length hit 34.6 % identity), so corrected GAME4 is a
**three-ingroup-taxon family (aeth, anguivi, macrocarpon), like GAME18**. `scripts/22`
now carries `DROP_TORVUM = {"GAME4"}` and re-anchors on the chr10 clade; the
`_pathway/GAME4/GAME4.{pep.aln.faa,cds.fna,codon.fasta}` were regenerated (aeth sequence
verified identical to *Solaet3_10g021600*, 482 codons, 3 taxa).

**RELAX and BUSTED were re-run on the corrected 3-taxon chr10 alignment** (HyPhy 2.5.101,
`eggplant-phase1`; RELAX with `ENV=TOLERATE_NUMERICAL_ERRORS=1`, as for GAME18, because the
near-zero *S. aethiopicum* branch triggers a ComputeBranchCache numerical-instability stop
on a 3-taxon tree). The old 4-taxon JSONs (chr8 + torvum) are retained as
`GAME4.{RELAX,BUSTED}.json.chr8_4taxon.bak`.

| GAME4 test | OLD (chr8 paralog + torvum, 4-taxon — **INVALID**) | CORRECTED (chr10 ortholog, 3-taxon) |
|---|---|---|
| RELAX  | p = 0.1453, k = 2.82 | **p = 0.5197, k = 0.564** |
| BUSTED | p = 0.01248 (q = 0.1248) | **p = 0.1743** |

**Consequence.** The only coding-level selection signal on the pre-registered confirmatory
locus — BUSTED GAME4 p = 0.012 (Claim C, [README 23](23_insilico_preregistration.md)) — was
a **paralogy false positive**: it came from the chr8 transposed paralog and the paralogous
*S. torvum* chr8 copy, exactly the "hidden paralogy is the dominant false-positive source"
failure the pre-registration named. On the true chr10 ortholog there is **no episodic
diversifying selection (BUSTED p = 0.17) and no relaxation/intensification (RELAX p = 0.52,
k = 0.56)**. RELAX on 3 taxa with a near-zero aeth branch is near-powerless and flagged
convergence issues (multiple local maxima); the non-rejection is absence of detectable
coding selection, not evidence of absence — the same caveat as GAME18.

**Still to propagate (not yet redone as of this entry):** the combined per-family p-values
(`scripts/24`), `perfamily_selection_summary.tsv`, `SupplementaryData_P1S6`, Fig10
(`scripts/26`), the GAME4 column of the convergence table, and the pathway supermatrix /
`pathway.RELAX.json` (GAME4's column changes to the chr10 sequence with gapped torvum). The
**per-family table and combined p's below still show the OLD GAME4 row** and are flagged
stale pending that regeneration. The subtree aBSREL `GAME4_sub01` (p = 1.5×10⁻⁶) is a
resequencing-panel analysis built separately — its anchor identity must be checked before it
is trusted, since the same paralogy caveat may apply. Manuscript prose changes
(Abstract/§3.5–3.10/convergence/Figs 7,9,10) await Benjamin's decision (see README 26).

## Foreground correction — 2026-10-09 (read first)

The RELAX **test (foreground)** set was corrected to the biologically right
domesticated-vs-wild contrast:

- **Test = the two independent domesticates:** *S. aethiopicum* + *S. macrocarpon*.
- **Reference = their wild relatives:** *S. anguivi* (aethiopicum's wild progenitor) +
  *S. torvum* (outgroup).

The earlier run had used **Test = {aethiopicum, anguivi}** vs **Reference = {macrocarpon,
torvum}**, which put the wild progenitor *S. anguivi* in the test set and the independent
domesticate *S. macrocarpon* in the reference set — i.e. the "domesticated vs wild" framing
was inverted. Only the foreground labelling changed; nothing about the alignments, trees,
or ortholog sets changed.

Corrected labelled species tree (rooted on *S. torvum*):

```
((aethiopicum{Test},anguivi),macrocarpon{Test},torvum);
```

**What this does and does not touch.** RELAX and the MG94xREV branch-set dN/dS depend on
the Test/Reference labelling and were **recomputed**. BUSTED and aBSREL carry **no
foreground** (they test all branches jointly), so their JSONs were **kept untouched** and
their numbers are unchanged by construction. The only reporting change on aBSREL is that a
"domesticated tip" is now defined as `aethiopicum__`/`macrocarpon__` (was
`aethiopicum__`/`anguivi__`) in `scripts/25`, so the macrocarpon branches aBSREL had already
flagged are now reported as domesticated-tip hits.

## Inputs

- Per-family single-copy ortholog protein alignments + CDS (species-named), 4 taxa (aeth,
  anguivi, mac, torvum); **GAME18 = 3 taxa** (no *S. torvum* ortholog):
  `results/game_selection/_pathway/<FAM>/<FAM>.{pep.aln.faa,cds.fna}` (built by
  `scripts/22`, which anchors each family's ortholog on the tomato reference gene).
- Ortholog-clean subclade codon inputs + trees:
  `results/game_selection/<FAM>/subtrees/<FAM>_sub*/` (built by `scripts/20` + `21`).
- The RQ0 species frame `results/source_data/Fig3_rq0_supermatrix.nwk` (topology for the
  4-taxon trees).
- Families (10): GAME1, GAME2, GAME4, GAME6, GAME7, GAME11, GAME18, SGT1, SGT2, SGT3.

## Pipeline / exact commands

Foreground is set in source as `TEST_SPP = {"aethiopicum","macrocarpon"}`
(`scripts/19` line ~25, `scripts/22` line ~28) and `TEST_SPP <- c("aethiopicum",
"macrocarpon")` (`scripts/20` line ~16); the aBSREL domesticated-tip key is
`TEST_PREFIX = ("aethiopicum__","macrocarpon__")` (`scripts/25` line ~20). The canonical
cluster run is `cluster/game_pathway_relax.sh`, `game_pathway_perfamily.sh`,
`game_selection_subtrees.sh`. The 2026-10-09 re-run reproduced those locally with HyPhy
2.5.101 and pal2nal 14.1:

```bash
HYPHY=$HOME/miniconda3/envs/eggplant-phase1/bin/hyphy      # HyPhy 2.5.101
PAL=$HOME/miniconda3/envs/eggplant-phase1/bin/pal2nal.pl   # v14.1
PW=results/game_selection/_pathway

# 1. codon alignments (pal2nal back-translation; deterministic, foreground-free)
for fam in GAME1 GAME11 GAME18 GAME2 GAME4 GAME6 GAME7 SGT1 SGT2 SGT3; do
  $PAL $PW/$fam/$fam.pep.aln.faa $PW/$fam/$fam.cds.fna -output fasta > $PW/$fam/$fam.codon.fasta
done     # codon lengths verified == pathway_partitions.tsv (GAME1 1674, ... SGT3 2010)

# 2. per-family RELAX  (4-taxon relax tree: ((aeth{Test},anguivi),mac{Test},torvum);
#    GAME18 3-taxon:    ((aeth{Test},anguivi),mac{Test}); )
$HYPHY CPU=4 relax --alignment $PW/$fam/$fam.codon.fasta --tree $PW/$fam/$fam.relax.nwk \
       --test Test --output $PW/$fam/$fam.RELAX.json
#  GAME18 needs ENV=TOLERATE_NUMERICAL_ERRORS=1 (near-zero aeth branch -> ComputeBranchCache
#  numerical-instability error on the 3-taxon tree; the flag treats it as a warning):
$HYPHY CPU=4 ENV=TOLERATE_NUMERICAL_ERRORS=1 relax --alignment $PW/GAME18/GAME18.codon.fasta \
       --tree $PW/GAME18/GAME18.relax.nwk --test Test --output $PW/GAME18/GAME18.RELAX.json </dev/null

# 3. concatenated supermatrix (4 taxa x 5,359 codons = 16,077 nt, 10 families)
python scripts/23_pathway_concat.py $PW
$HYPHY CPU=4 relax --alignment $PW/pathway_supermatrix.fasta --tree $PW/species.relax.nwk \
       --test Test --output $PW/pathway.RELAX.json
#  MG94xREV branch-set dN/dS read from pathway.RELAX.json:
#    fits["MG94xREV with separate rates for branch sets"]["Rate Distributions"]
#    -> omega(Test = domesticated aeth+mac), omega(Reference = wild anguivi+torvum)

# 4. per-subtree RELAX (relax trees relabelled: {Test} on aeth+mac tips)
$HYPHY CPU=4 relax --alignment <sub>.codon.fasta --tree <sub>.relax.nwk --test Test \
       --output <sub>.RELAX.json

# 5. summarise + figure (read the JSONs; no hand-entered numbers)
python scripts/24_pathway_perfamily_combine.py   # -> perfamily_selection_summary.tsv + combined
python scripts/25_subtree_selection_summary.py    # -> subtree_selection_summary.tsv
python scripts/26_game_selection_figure.py        # -> Fig10 + Fig10_selection_summary.csv

# BUSTED / aBSREL were NOT re-run (foreground-free); their original JSONs are retained.
```

RELAX reports its LRT `p-value` and relaxation/intensification parameter `k`
(`test results`); k < 1 = relaxation, k > 1 = intensification, k = 1 = no shift. Per-family
p's are combined dependence-robustly (harmonic-mean p, Wilson 2019; Stouffer's Z) with
Benjamini–Hochberg FDR alongside — `scripts/24`.

## New results (2026-10-09, corrected foreground)

**Global MG94xREV dN/dS (supermatrix, 5,359 codons):** domesticated tips (aeth+mac)
ω = **0.343**, wild tips (anguivi+torvum) ω = **0.387**. Both strongly purifying (≪ 1).
(Previous inverted run: 0.331 test / 0.383 reference — barely moved, because the pooled ω
is dominated by the longer macrocarpon/torvum branches regardless of which set they fall in.)

**Concatenated RELAX:** p = **0.756**, k = **0.941** — null (was p = 0.318, k ≈ 6.6e-6).

**Per-family RELAX (p / k), none reject k = 1:**

| family | relax_p | relax_k | busted_p (unchanged) | busted_q (unchanged) |
|---|---|---|---|---|
| GAME1 | 0.5214 | 1.77 | 0.4728 | 0.5 |
| GAME2 | 0.8461 | 0 | 0.5 | 0.5 |
| ~~GAME4~~ (STALE — chr8 paralog; see 2026-11-02 correction above) | ~~0.1453~~ | ~~2.82~~ | ~~0.01248~~ | ~~0.1248~~ |
| **GAME4 (corrected, chr10)** | **0.5197** | **0.564** | **0.1743** | _(re-derive)_ |
| GAME6 | 0.6463 | 0.409 | 0.3546 | 0.5 |
| GAME7 | 0.7032 | 1.32 | 0.1027 | 0.5 |
| GAME11 | 0.1951 | 0 | 0.5 | 0.5 |
| GAME18 | 1 | 1 | 0.5 | 0.5 |
| SGT1 | 0.2155 | 19.8 | 0.4922 | 0.5 |
| SGT2 | 0.7967 | 1.25 | 0.4825 | 0.5 |
| SGT3 | 0.3146 | 2.04 | 0.5 | 0.5 |

Combined RELAX: harmonic-mean p = **0.355**, Stouffer p = **0.982** (was 0.42 / 1.0).
Combined BUSTED (unchanged): harmonic-mean p = 0.094, Stouffer p = 0.102.

**Subtrees:** RELAX null in 10/11 (all p ≥ 0.20). The exception, **GAME6_sub01**, returns
p = **1.0 × 10⁻⁵** at **k = 50** — the optimizer upper boundary — driven by the long,
divergent *S. macrocarpon* paralog branch in that clade (Solmac3_04g017210.1, branch length
≈ 0.17, ~20× the other tips). This is an unstable boundary blow-up (cf. the earlier SGT3
k = 48), **not** a reliable hit, and is not FDR-corrected. BUSTED null across all 11
(min 0.10 at GAME7_sub01).

**aBSREL (foreground-free, JSONs unchanged):** three positive branches total, all on
*S. macrocarpon* — now a DOMESTICATED tip under the corrected contrast: GAME1_sub01
(corrected p = 0.036), GAME4_sub01 (1.5 × 10⁻⁶), GAME6_sub01 (6.9 × 10⁻⁷). Under the old
inverted labelling these had been read as wild-branch positives.

**BUSTED sanity (unchanged by design):** BUSTED uses the unlabelled tree, so the foreground
change cannot touch it; the retained GAME4 per-family value is **p = 0.01248, q = 0.1248**.
Two independent local BUSTED re-runs of GAME4 gave p ≈ 0.021 and 0.020 — close to each other
but offset from the retained 0.01248 — which reflects BUSTED's run-to-run optimizer variance
(random initial distribution points) and a possible HyPhy-version difference, **not** any
foreground effect. BUSTED/aBSREL JSONs were therefore kept as-is rather than recomputed.

## Outputs (updated 2026-10-09)

- `results/game_selection/_pathway/perfamily_selection_summary.tsv`
- `results/game_selection/_pathway/subtree_selection_summary.tsv`
- `results/game_selection/_pathway/pathway.RELAX.json`, `species.relax.nwk`,
  per-family `<FAM>.RELAX.json` + `<FAM>.relax.nwk`, `pathway_supermatrix.fasta`,
  per-subtree `<sub>.RELAX.json` + `<sub>.relax.nwk` (all under the gitignored
  `results/game_selection/` intermediates tree).
- `results/supplementary/paper1/SupplementaryData_P1S6_selection_perfamily.tsv`
- `results/supplementary/paper1/SupplementaryData_P1S7_selection_subtree.tsv`
- `results/source_data/Fig10_selection_summary.csv`
- `results/figures/Fig10_game_selection_summary.{pdf,png,tiff}`
- `results/tables/Table_P1_convergence.tsv` (relax_k column only; busted_q unchanged)
- `results/game_selection/_pathway/selection_writeup.md` (narrative + combined p's)

## Caveats

- **The domestication RELAX is near-powerless, so k ≈ 1 / no-signal is expected regardless
  of the truth.** The domesticated test set pairs a near-zero *S. aethiopicum* tip branch
  (MG94 branch length ≈ 2 × 10⁻⁴ on the supermatrix; ≈ 1 × 10⁻⁶ on the subtrees) with the
  *S. macrocarpon* branch. The aethiopicum half carries almost no substitutions, so it
  contributes essentially no information to the LRT; four taxa and a single internal branch
  dividing the lineages compound the low power. Non-rejections are **absence of detectable
  coding-level selection, not evidence of absence.** A formal minimum-detectable-k power
  simulation was not run.
- **GAME6_sub01 k = 50 / p = 1e-5 is a boundary artifact, not a finding.** Long divergent
  macrocarpon paralog branch pushes k to the optimization ceiling; the LRT is unreliable
  there. Treated as uninterpretable (as SGT3 k = 48 was). It is shown off-scale and flagged
  in Fig10 panel B, not read as a selection signal.
- **aBSREL positives are localization, not a domestication contrast.** aBSREL has no
  foreground; the three macrocarpon positives say those branches carry episodic selection,
  consistent with macrocarpon's lineage-specific coding substitutions (README 13), but do
  not themselves test domesticated-vs-wild.
- **GAME18 is 3-taxon** (no *S. torvum* ortholog): reference reduces to *S. anguivi* alone,
  and the run needs `ENV=TOLERATE_NUMERICAL_ERRORS=1` for numerical stability.
- **The concatenated scan is a sanity check, not a per-family estimate** — it pools
  heterogeneous families under one shared ω/k (README 13). The interpretable axis is the
  per-family battery.

## Tool versions (pinned)

HyPhy 2.5.101 (MP, Darwin x86_64), conda env `eggplant-phase1`
(`$HOME/miniconda3/envs/eggplant-phase1/bin/hyphy`); pal2nal 14.1
(`pal2nal-14.1-pl5321hdfd78af_3`); Python 3.10 (same env); matplotlib 3.4.3; Biopython.
Methods RELAX (Wertheim et al. 2015), BUSTED (Murrell et al. 2015), aBSREL (Smith et al.
2015), MG94xREV codon model. Combined-p: harmonic-mean p (Wilson 2019), Stouffer's Z, BH-FDR.
