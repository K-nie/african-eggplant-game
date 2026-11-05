# RNA-seq run inventory — BioProject PRJNA523664 (reviewer plan item 1)

**Status: complete (2026-11-03).** Decides whether any Shum (or non-Gilo) transcriptome exists
in the Song et al. (2019) BioProject, and therefore whether the Shum-RNA analyses (plan items
2–6) are possible. Answer: **no.**

## Method

NCBI eutils (esearch + efetch runinfo) over `PRJNA523664[BioProject]`, then efetch of the
BioSample full records for the transcriptomic samples. Queried 2026-11-03.

## Result

**81 runs total: 71 WGA (whole-genome DNA, the resequencing panel) + 10 RNA-Seq
(transcriptomic).** All 10 RNA-seq runs come from a **single *Solanum aethiopicum* plant**,
one BioSample per organ:

| BioSample | tissue | runs | n |
|---|---|---|---|
| SAMN10986203 (SOLAE_RNA_leaf) | leaf | SRR8640108, 116, 117, 119, 169 | 5 |
| SAMN10986205 (SOLAE_RNA_fruit) | fruit | SRR8640171, 172 | 2 |
| SAMN10986206 (SOLAE_RNA_flower) | flower | SRR8640173, 174 | 2 |
| SAMN10986204 (SOLAE_RNA_root) | root | SRR8640170 | 1 |

**Every RNA BioSample records `cultivar="not collected"` and `ecotype="not collected"`** —
the cultivar group (Gilo / Shum / Kumba) is **not in the metadata**.

## Bearing on the manuscript

1. **No Shum transcriptome exists.** The claim that the organ contrast cannot be tested with
   expression data is **correct and stands** — plan items 2–6 (Shum atlas, Gilo–Shum per-organ
   comparison, genome-wide expression null, Shum regulators, chr8 paralog in Shum) **cannot be
   run**: there is no second cultivar group's RNA-seq, and only one genotype total.
2. **Correction needed:** the atlas genotype is described as "Gilo" in §3.10 / §2.10, but the
   BioSample gives no cultivar group ("not collected"). Reframe as **"a single *S. aethiopicum*
   genotype (cultivar group not recorded in the BioSample)"** rather than "Gilo". This does not
   change any result (the atlas is within-genotype either way) but removes an unsupported label.
3. The within-genotype atlas therefore remains the ceiling for expression evidence; the organ
   partition's second line of evidence must come from elsewhere (pangenome expression table —
   plan items 7–8 — or SV/coding comparisons across the extra genomes, items 10–13), not from
   Shum RNA-seq.

## Reproduce

```bash
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=PRJNA523664%5BBioProject%5D&retmax=300&usehistory=y"
# -> WebEnv; then efetch rettype=runinfo; filter LibraryStrategy==RNA-Seq
# -> efetch db=biosample for the transcriptomic BioSamples (cultivar/tissue attributes)
```

## Tool versions

NCBI eutils (live service, queried 2026-11-03); edirect/curl.

---

## Items 7–8 — chr8 paralog silent across the clade (Benoit et al. 2025 pangenome expression)

**Status: complete (2026-11-03).** Source: `SolPanGenomics_RNAexpression_TPM.tar.gz` (SolGenomics
pangenome FTP) — per-species TPM matrices (19 Solanum species). The columns are per-accession /
replicate libraries with **no tissue labels** in the table, so the *organ* pattern (item 8) is not
resolvable here; the silent-vs-expressed contrast (item 7) is.

TPM of the two GAME4 copies across the four study species (over all samples in each species file):

| copy | S. aethiopicum | S. anguivi | S. macrocarpon | S. torvum |
|---|---|---|---|---|
| **chr8 paralog** mean / max | 0.00 / 0.05 | 0.00 / 0.00 | 0.02 / 0.25 | 0.06 / 0.32 |
| **chr10 GAME4** mean / max | 55.1 / 250 | 55.4 / 329 | 238.9 / 487 | absent (no chr10 copy) |

Gene IDs (exact, from OG0000319): chr10 GAME4 = Solaet3_10g021600 / Solang8_10g021550 /
Solmac3_10g020950; chr8 paralog = Solaet3_08g005700 / Solang8_08g006260 / Solmac3_08g005930 /
Soltor1_08g005850.

**Item 7 result:** the chr8-lineage paralog is **transcriptionally silent in all four species**
(max < 0.35 TPM in every species), while the chr10 GAME4 is strongly expressed wherever it exists.
This extends the "chr8 = silent transposed paralog, chr10 = functional GAME4" resolution from the
single Gilo genotype (README 26) to **four species** — clade-wide support for the paper's central
GAME4 result. **Item 8:** the chr10 GAME4 is expressed across the clade, but the Benoit table
carries no tissue annotation, so whether that expression is fruit-biased across species cannot be
tested here (stated as a limitation).

---

## Item 10 — within-species coding conservation (9 extra S. aethiopicum genomes)

**Status: complete (2026-11-03).** Nine additional *S. aethiopicum* assemblies from the Benoit
et al. (2025) SolGenomics pangenome FTP (Saet_804750136, _804750187, _PI247828, _PI374695,
_PI441895, _PI441899, _PI666075, _PI666076, _PI666078). The 11 Solaet3-v1.5 GAME/SGT reference
proteins (GAME4 = the chr10 ortholog Solaet3_10g021600) were diamond-blastp'd against each
accession's proteome; best hit per gene; mismatches = amino-acid differences.
Table: `results/tables/Table_P1_within_species_coding.tsv`.

**Result:** the pathway proteins are **near-invariant across the species**. GAME2, GAME6, GAME11,
GAME17, SGT1 and SGT3 are **100% identical in all nine accessions (0 AA differences)**; GAME1,
GAME7 and GAME18 differ by at most 2–3 residues in isolated accessions; SGT2 by 2–3. **GAME4
(chr10) is 100% identical in 8 of 9 accessions** (PI441895: 7 AA diffs). This converts the
single-genome "≈0 substitutions on the *S. aethiopicum* branch" into a within-species result:
coding conservation of the GAME/SGT pathway holds across *S. aethiopicum*.

**Caveat (GAME4 / PI247828):** in PI247828 the GAME4 best hit is a **72.7%-identity paralog**
(the chr8-lineage copy), i.e. the chr10 ortholog is not cleanly recovered in that accession's
annotation — the same paralogy trap as the reference, not a divergent GAME4. The 96.8% mean for
GAME4 is this one paralog hit pulling down eight 100%-identity orthologs.

**Cultivar groups:** PI441895 = Gilo and 804750136 = Aculeatum (known from an older survey);
the remaining seven to be recorded from Benoit et al. (2025) Supplementary Table 1.

## Tool versions
diamond 2.x, MAFFT (eggplant-phase1); genome bundles from SolGenomics pangenomics FTP (Dec 2024).

---

## Item-10 follow-up checks (2026-11-03)

**SGT2 — the "S. aethiopicum-branch substitution" is a private reference allele.** The single
polarised aethiopicum-branch substitution in the pathway is SGT2 **E→K at reference residue 306**
(Fitch on the 4-taxon pathway alignment: aeth K, anguivi/macrocarpon/torvum E). Aligning the nine
extra S. aethiopicum genomes' SGT2: **all nine carry E at position 306**, as do anguivi and
macrocarpon. The Gilo reference K is therefore **private to that one accession, not a fixed species
substitution**. Since this was the only polarised aethiopicum-branch coding change, the claim
"one substitution on the S. aethiopicum branch" should become **"no fixed coding substitutions on
the S. aethiopicum branch"** (the single apparent one is a private reference allele) — stronger and
cleaner. [NB: SGT2 is also the strongest fruit-branch locus, so the Gilo reference carrying a
private SGT2 allele is worth noting there too.]

**GAME4 in PI247828 — present but unannotated.** tblastn of the chr10 GAME4 protein against the
PI247828 genome assembly finds the ortholog at the syntenic **chr10 ~77.56 Mb** locus, HSPs tiling
the full 482-aa query at 90–100% identity. The proteome best hit (72.7% paralog, "122 differences")
was because the chr10 copy is **missing from that accession's annotation**, not divergent. GAME4 is
present in all nine accessions.

**GAME4 in PI441895 (Gilo) — 7 real substitutions.** Best hit = full-length chr10 copy
(Solaetbc2072_10g021830, 482 aa), 7 true amino-acid substitutions, **no gaps / gene-model
difference** (I18M, N67D, A76P, S151F, Q209K, L220F, N337D). Genuine within-species GAME4 variation
(98.5% identity), not an annotation artefact.

**Item 8 — not testable.** The pangenome TPM columns are internal library labels (e.g. `Saet-1_S1`),
**not SRA or BioSample accessions**, so tissue cannot be recovered and the cross-species fruit-bias
question stays open (limitation).

**References verified (Crossref):** Haliński ŁP, Topolewska A, Rynkowska A, Mika A, Urasińska M,
Czerski M, Stepnowski P. 2019. Genet Resour Crop Evol 66:89–103. doi:10.1007/s10722-018-0699-1.

---

## SGT2 panel check + within-species variant verification (2026-11-03)

**E306K and Q499R are segregating in the resequencing panel — not private to the reference.**
The two SGT2 positions where the Solaet3 reference differs from all nine pangenome accessions
map to chr9:71918471 (residue 306) and chr9:71920281 (residue 499). Querying the 54-accession
reseq VCF (group allele frequencies):

| SGT2 variant | chr9 pos | derived allele | Gilo | Shum | anguivi (wild) | in P1S5 |
|---|---|---|---|---|---|---|
| **E306K** (reference carries K) | 71918471 | K | **0.31** | 0.12 | 0.00 | yes: δ=0.189, F_ST=0.080 |
| **Q499R** (9 accessions carry R) | 71920281 | R | **0.60** | 0.14 | 0.25 | — |

**Revised interpretation.** No substitution is *fixed* on the S. aethiopicum branch (so "no fixed
substitution" stands and the aethiopicum-branch fixed total = 0). But E306K is **not private to the
reference plant** — it is a segregating missense variant at 31 % in Gilo, 12 % in Shum, **absent in
wild S. anguivi** (a cultivation-associated, fruit-crop-biased allele), inside SGT2, the top
fruit-branch locus; Q499R is similarly Gilo-biased (60 % / 14 %). These are descriptive
within-species coding variants in the strongest organ locus (both below the δ≥0.35 floor), not
fixed domestication substitutions. **Wording:** "the only apparent aethiopicum-branch change, SGT2
E306K, is a segregating within-species variant (not fixed; 31 % in Gilo, 12 % in Shum, absent in
wild S. anguivi)" — not "private to the reference".

**GAME1/GAME7/GAME18 verification (full-length alignment, as for PI441895):**
- **GAME7 / PI247828:** 2 clean substitutions — S121L, M187T.
- **GAME18 / PI247828:** 3 clean substitutions — R19H, E21D, I23N (clustered, residues 19–23).
- **GAME1 / PI441899:** a **gene-model difference** (hit 514 aa vs reference 554 aa, 40-residue
  truncation) — G473D/L511M are in a shortened model, **not a clean substitution set**; flagged
  UNVERIFIED and excluded from the confirmed set.

**Verified within-species variant set:** `results/tables/Table_P1_within_species_variants.tsv`
(SGT2 E306K, Q499R [panel-confirmed]; GAME4/PI441895 7 subs; GAME7 2; GAME18 3; GAME1 flagged
gene-model). This is the input for the structural mapping (item 19).

---

## Building on item 7 — paralog constraint test + 10-locus anchoring audit (2026-11-03)

**Step 1 — is the silent chr8 paralog under relaxed constraint? NO (not supported).** RELAX on the
GAME4-superclade codon alignment (chr8 lineage = test, chr10 = reference, tomato+potato outgroup;
HyPhy 2.5.101): **k = 0.54, p = 0.057 (non-significant)**; MG94 dN/dS per lineage: chr8 (test)
ω = 0.44, chr10 (reference) ω = 0.69. The chr8 lineage is if anything **more** constrained, not
relaxed — the opposite of the "silent paralog drifting toward neutrality mimics selection"
prediction. The false GAME4 signals are therefore explained by **paralogy / long-branch model
violation (the paper's existing explanation), not relaxed constraint**; the relaxation claim is not
made and nothing is weakened.

**Step 3 — audit of the other 10 loci (removes the main limitation).**
`results/tables/Table_P1_locus_anchoring_audit.tsv`. For each of GAME1/2/6/7/11/17/18 and SGT1-3:
tomato-tag chromosome vs the dominant tomato chromosome of its ±15 flanking genes (synteny),
pangenome expression, and orthogroup composition. **Result: none is a GAME4-like misanchoring.**
Eight are cleanly syntenic (tag = neighbourhood) and expressed; GAME11 carries no tomato tag but is
syntenic and highly expressed (5,710 TPM). GAME17 and GAME18 show a tag-vs-neighbourhood chromosome
mismatch, **but both are single-copy orthogroups (no paralog to confuse) and both expressed**, so
the annotated copy is the functional gene — not a silent transposed paralog. GAME4's situation was
unique: a paralog-inflated orthogroup (5:4:5:1) with the tomato tag on the silent chr8 copy and the
true expressed ortholog on chr10. **Conclusion: GAME4 was the only misanchored gene; the other ten
are confirmed** — the stated limitation becomes a result.

Steps 2 (retrocopy/promoter), 4 (across 19 Solanum species), 5 (tissue labels — columns are not
SRA/BioSample IDs, so untestable) pending.

**Step 2 — gene structure: the chr8 paralog is a TE-degraded DNA transposition, not a retrocopy.**
Both the chr8 and chr10 GAME4 copies retain **8 CDS exons** in all four species (intron-bearing), so
the chr8 copy is NOT a retrocopy (retrocopies are intronless). It does have a **~3 kb larger gene
body** (aeth chr8 ~8.9 kb vs chr10 ~6.1 kb; total intron 7,439 vs 4,654 bp, mostly introns 3–4),
driven by TE invasion: the chr8 gene body is **69 % TE-covered (28 TE features)** versus 30 % for the
functional chr10 copy (Saethiopicum.te.gff3, EDTA). Both copies' 3 kb upstream regions are similarly
TE-rich (71–75 %), so there is no clean chr8-specific promoter-TE difference — the mechanism reads as
a DNA-level transposed duplicate whose gene body has been heavily degraded by TEs, consistent with a
long-silenced non-functional paralog, rather than a promoter deletion.

**Step 4 (across 19 Solanum species)** needs the pangenome genome annotations for the other ~15
species (not downloaded; the 4 study species already show the chr8 paralog silent clade-wide, item 7).
**Step 5 (tissue labels)** is not possible — the TPM columns are internal library labels, not
SRA/BioSample IDs.

---

## Item 19 — structural mapping of the verified variants (2026-11-03)

`scripts/69_structural_variant_mapping.py`; table `results/tables/Table_P1_structural_variant_map.tsv`.
Descriptive only (no ddG, no docking). All 10 ColabFold AlphaFold2 models reused; the **GAME4 model
is the verified chr10 ortholog** (exact 482-aa sequence match to Solaet3_10g021600). Per-residue
pLDDT = model B-factor; RSA = Shrake-Rupley SASA / Tien-2013 max-ASA (surface > 0.25); distance =
CA-CA to the active-site landmark (P450 heme-ligating Cys in the F..G..C.G motif; UGT PSPG box).

**29 variants mapped (within-species + segregating-organ + the 13 S. macrocarpon GAME4 subs):
19 surface, 0 in a functional motif, 0 within 10 Å of the active site, all 29 away.** The closest
any variant comes to the P450 heme-Cys is 12.9 Å (macrocarpon P143S); within-species GAME4 variants
sit 19–47 Å away; SGT2 variants 14–18 Å from the PSPG region. **Headline:** none of the within-
species or between-species coding variation lies in or near the catalytic core — a structural reason
the enzymes are conserved in function, not only in sequence.

**Caveats:** (1) the three GAME18 variants (R19H, E21D, I23N) sit in the **low-confidence N-terminus
(pLDDT 31–34)** — flagged, not interpreted. (2) SGT2's PSPG box was located by a fallback (last 44
residues) rather than the canonical W.PQ motif; the "away" call holds either way. (3) Pending as
ranking aids: ESM-2 log-likelihood ratios, per-position variability across the 19 pangenome species,
GAME17's organ-segregating missense (no GAME17 model in the leadenz set), the non-GAME4 families'
macrocarpon substitutions, and the pymol supplementary figure.

---

## Item 19 CORRECTED — proper active-site landmarks (2026-11-03)

The first pass measured distance to the heme-ligating **Cys** (proximal face, away from substrate) and
used a fallback for the UGT sugar site — both wrong. Redone with **substrate-bound crystal templates
superposed onto each model** (PyMOL cealign):

- **P450s (GAME4, GAME6, GAME7):** template **6A15 = CYP90B1 + heme + bound CHOLESTEROL** (a plant
  steroid P450). Distances to the **heme iron** and to the **bound cholesterol (the actual substrate
  pocket)**. Superposition tight (the GAME P450s are close homologues).
- **UGTs (SGT2, GAME1, GAME18, …):** template **2C1Z = UGT71G1 + UDP-sugar donor (U2F) + acceptor
  (KMP)**. Distances to the **sugar-donor site** and the **acceptor site** (cealign RMSD 3.7–5.0 Å;
  SGT2 is a large sterol-GT so its placement carries more uncertainty — noted).

**Model identity:** all 9 reused models are **exact sequence matches** to their Solaet3 v1.5 proteins
(GAME4 = chr10 Solaet3_10g021600). GAME17 has no model (to build on the cluster).

**Corrected P450 result (distance to heme Fe / to cholesterol):** every variant is **away** (>10 Å
from both) **except GAME4 L220F = 9.1 Å from the substrate ("near", not in-pocket)** — present in
both the within-species and macrocarpon sets. Critically, the two candidates flagged by the
reviewer are **not** in the pocket: **GAME7 S121L = 16.5 Å**, **GAME4 P143S = 13.2 Å** from the
cholesterol. GAME4 within-species variants sit 9.1–45 Å from the substrate.

**Corrected UGT result (SGT2):** both Gilo-biased variants are **away** from the sugar-donor and
acceptor sites — **E306K 26.4 / 25.3 Å, Q499R 12.7 / 26.4 Å** (donor / acceptor). The earlier
fallback (13.9 / 17.9 Å) gave the same "away" verdict but was ungrounded; the template-based values
confirm it.

**So far, no variant falls in the catalytic core; the closest is GAME4 L220F at 9.1 Å (near, not in).**
GAME18 R19H/E21D/I23N stay excluded (low pLDDT 31–34, pending the gene-model check).

**Still pending for a paper-ready "whole set" statement:** the other six families' 26 macrocarpon
substitutions + their within-species variants (positions to extract, models in hand except GAME17);
the **GAME17 ColabFold model**; **ESM-2 LLR** and **cross-Solanum variability** (ESM-2 not installed
locally; 19-species sequences not downloaded). SRS1–6 annotation is superseded by the direct
bound-substrate distance (more rigorous than SRS boundaries).

## Item 19 — full coverage with corrected landmarks (2026-11-03)

`results/tables/Table_P1_structural_variant_map.tsv` now covers the **whole verified variant set**:
all within-species variants, the two GAME4 segregating-organ missense, and **all 39 S. macrocarpon
substitutions** (GAME4 13 + the 26 across GAME1/2/6/7/11/18/SGT1/SGT3, Fitch-polarised). Landmarks:
P450s on **6A15 (CYP90B1 + heme + cholesterol)** — distance to heme Fe and bound substrate; UGTs on
**2C1Z (UGT71G1 + UDP-sugar + acceptor)** — distance to donor and acceptor. Classification: in-core
(<6 Å of substrate/donor/acceptor OR <8 Å of heme iron), near (8–10 Å), away (>10 Å).

**Result (53 of 55 mapped; GAME11 and GAME17 excepted):**
- **within-species (14): 0 in-core, 1 near, 13 away** — the one "near" is GAME4 L220F (9 Å from the substrate).
- **segregating-organ (2): 0 in-core, 2 away.**
- **macrocarpon (38): 0 in-core, 4 near, 34 away** — near: GAME1 T125S (9 Å acceptor), GAME7 V393I
  (8 Å substrate), GAME18 I110L (8 Å acceptor), GAME4 L220F (9 Å substrate).

**No variant — within-species or between-species — falls within a substrate-recognition pocket, the
heme pocket, or the sugar-donor-binding region** (nothing <6 Å of substrate/donor or <8 Å of heme
iron). The five pocket-periphery "near" variants (8–9 Å) are candidates for functional testing, not
active-site residues. This is the structural reason the enzymes are functionally conserved.

**Not yet covered:** GAME11 I285V (a 2-oxoglutarate/Fe(II) dioxygenase — different active site, needs
a 2OG template); GAME17 (no model — ColabFold job to build; its 4 organ-segregating missense pending
the model); ESM-2 LLR and cross-Solanum per-position variability (ESM-2 not installed locally; 19-
species sequences not downloaded). SGT1's UGT superposition is the weakest (cealign RMSD 6.0 Å) so its
single macrocarpon sub L154F ("away") carries more uncertainty — noted.

## Item 19 v2 — review-driven corrections (2026-11-03)

A reviewer pass raised four issues with the item-19 table above. All four are addressed here;
`scripts/72_structural_variant_mapping_v2.py` supersedes `scripts/69` and the scratchpad pass, and
rewrites `results/tables/Table_P1_structural_variant_map.tsv` (+ new
`results/tables/Table_P1_structural_superposition_qc.tsv`). The counts in the section above are
superseded by the ones here.

**(1) GAME4 variant numbering — off-by-one found and fixed.** Three GAME4 positions recurred across
the within-species (Gilo PI441895) and *S. macrocarpon*-branch sets: 76 (A→S macro / A→P Gilo), 220
(L→F both), 336/337 (N→D, one residue apart). The last pair flagged a possible numbering offset.
Direct check of every claimed WT letter against the reference protein (Solaet3_10g021600 = the
AlphaFold model, 482 aa) shows: every within-species WT matches at its stated position, and every
macrocarpon WT matches **except N336D** — the reference has **S335/S336/N337** (a double serine then
the asparagine), so the macrocarpon call is an off-by-one and is really **N337D**, the *same residue*
as the within-species N337D. After renumbering on the single reference, positions 76, 220 and 337 are
the same residues in both sets. `scripts/71_game4_shared_sites.py` reads them across taxa (MAFFT
L-INS-i of the chr10 orthologs + tomato/potato GAME4 + the *S. torvum* chr8 paralog;
`results/tables/Table_P1_game4_shared_sites.tsv`):

| ref pos | aeth | anguivi | macrocarpon | tomato | potato | torvum(chr8 par.) | reading |
|--------:|:----:|:-------:|:-----------:|:------:|:------:|:-----------------:|---------|
| 76  | A | A | **S** | A | A | V | ancestral A; macro→S and Gilo→P are *different* derived alleles at one recurrent site |
| 220 | L | L | **F** | L | L | L | ancestral L (incl. anguivi + both outgroups); F derived, and present in **both** macro and Gilo → shared standing variation |
| 337 | N | N | **D** | N | N | N | ancestral N; D derived, present in **both** macro and Gilo → shared standing variation |

So two sites (220, 337) carry the *identical derived allele* in both the macrocarpon-branch
reconstruction and a within-*S. aethiopicum* genotype, against an ancestral state fixed in *S. anguivi*
and the tomato/potato outgroup. They were scored as "macrocarpon-branch substitutions" but are
polymorphic within the aeth+macro clade — standing variation (or recurrence), not macrocarpon-fixed
differences. *S. torvum* has no chr10 GAME4; its chr8 paralog (shown) is L at 220 and N at 337.
→ **Consequence for §3.7 substitution-burden counting is Benjamin's to decide** (reframe 220/337 as
shared/segregating rather than macro-fixed). The structural artifact keeps N337D with a shared-variation
note; no manuscript prose edited.

**(2) Distances recomputed as minimum heavy-atom (side chain), not Cα; RMSD + TM-score reported.**
Each template is TM-aligned (tmtools 0.3.0) onto its model (CA + sequence); the returned rotation/
translation is applied to the template ligand heavy atoms, and the reported distance is the minimum
over *all* heavy atoms of the variant residue to the feature. Feature positions carry the superposition
error, so the paper wording is "within ~N Å of the modelled substrate/donor position," not "in the
pocket." Per-model superposition QC (`Table_P1_structural_superposition_qc.tsv`):

| class | genes | RMSD (Å) | TM-score (model-norm) | fit |
|-------|-------|---------:|----------------------:|-----|
| P450 (6A15) | GAME4 / GAME6 / GAME7 | 2.44 / 2.38 / 2.32 | 0.82 / 0.76 / 0.76 | appropriate |
| family-1 UGT (2C1Z) | GAME1 / GAME2 / GAME18 | 2.73 / 2.99 / 3.01 | 0.71 / 0.76 / 0.77 | appropriate |
| UGT80 sterol GT (2C1Z) | SGT1 / SGT2 / SGT3 | 4.28 / 4.27 / 4.19 | **0.52 / 0.52 / 0.49** | **WRONG FAMILY** |

Switching to heavy-atom distances pulled two residues closer than the Cα estimates and moved one
across the 6 Å line (GAME18 I110L: Cα ~8 Å → heavy-atom 5.1 Å to the modelled acceptor).

**(3) SGT1/SGT2/SGT3 are UGT80 sterol 3β-glucosyltransferases, NOT solanidine (glycoalkaloid) GTs.**
This is the most consequential point. Tomato anchors, lengths, and best characterised matches:

| gene (ms) | tomato anchor | SlSGT | length (aa) | assignment |
|-----------|---------------|-------|------------:|------------|
| SGT1 | Solyc06g007980 | SlSGT1 | 624 | sterol 3β-glucosyltransferase, UGT80 family (EC 2.4.1.173) |
| SGT2 | Solyc09g061860 | SlSGT2 | 624 | sterol 3β-glucosyltransferase, ortholog of Arabidopsis UGT80A2/UGT80B1 |
| SGT3 | Solyc04g071540 | SlSGT3 | 670 | sterol 3β-glucosyltransferase, "UGT80B1 isoform" |

Evidence: (a) length — all three are 624/624/670 aa, the size class of UGT80 sterol GTs (N-terminal
extension), vs the ~450–554 aa family-1 UGTs that do glycoalkaloid-aglycone glycosylation (GAME1 554,
GAME2 502, GAME18 468); (b) tomato annotations — Solyc09g061860 = SlSGT2, explicit ortholog of
*Arabidopsis* UGT80A2/UGT80B1 (Ramírez-Estrada et al. 2017, *Front. Plant Sci.* 8:984); Solyc06g007980
= SlSGT1 (sterol glycosyltransferase; Cisneros et al. 2023, *J. Exp. Bot.* 74(5):1564–1578,
doi:10.1093/jxb/erac361 — down-regulation perturbs development, viroid susceptibility); Solyc04g071540 = SlSGT3, annotated "sterol 3-beta-
glucosyltransferase UGT80B1 isoform"; (c) function — UGT80 SGTs glycosylate the C-3 hydroxyl of
membrane sterols to make steryl glycosides (general sterol metabolism), a different reaction from the
solanidine/solasodine GTs of the SGA pathway. They share only the "SGT" abbreviation with the potato
solanidine GTs (McCue et al. 2005–2007), which in current nomenclature are GAME1/GAME17/GAME18/GAME2.
(d) structural — the family-1 UGT template (2C1Z) fits them at RMSD 4.2–4.3 Å / TM ≈ 0.49–0.52, far
worse than the genuine family-1 UGTs (2.7–3.0 Å / 0.71–0.77); no suitable UGT80+substrate template is
available locally. **→ SGT1/2/3 active-site distances are NOT interpretable and are excluded from the
pocket summary.** The manuscript labels them "sterol glucosyltransferases" (literally correct), but
their *inclusion as SGA-pathway genes* is the question — their role in glycoalkaloid biosynthesis is
not established the way the GAME genes' is. **This is flagged for Benjamin; no prose edited.**

**(4) Revised summary — distinct residues per group, pLDDT ≥ 50, interpretable only.** Ten variants
sit in pLDDT < 50 regions (GAME18 N-terminal R19H/E21D/I23N 31–34; GAME1 C-terminal E514S/C515H 30/27;
GAME2 G339D 44) and are excluded, not merely flagged; the six SGT1/2/3 variants are excluded as
wrong-family.

- **within-species: 9 distinct residues** (GAME4 ×7: 18, 67, 76, 151, 209, 220, 337; GAME7 ×2: 121, 187)
  — 0 in-core, 1 near (GAME4 L220F), 8 away. (Excludes GAME18 R19H/E21D/I23N pLDDT<50, SGT2 E306K/Q499R wrong-family.)
- **segregating-organ: 2 distinct** (GAME4 209, 337) — both away.
- **macrocarpon-branch: 28 distinct** — 1 in-core (GAME18 I110L), 3 near (GAME1 T125S, GAME7 V393I,
  GAME4 L220F), 24 away. (Excludes GAME1 E514S/C515H, GAME2 G339D pLDDT<50; SGT1 L154F, SGT3 ×3 wrong-family.)

**Near set (6–10 Å, heavy-atom, interpretable):** GAME4 L220F 8.8 Å to cholesterol (both groups, same
residue); GAME7 V393I 6.3 Å to cholesterol; GAME1 T125S 6.9 Å to acceptor / 7.5 Å to donor.

**In-core set (<6 Å):** GAME18 **I110L** 5.1 Å to the modelled acceptor (but 10.7 Å from the sugar-
donor). It is a *between-species* (macrocarpon-branch), *conservative* Ile→Leu change, surface-exposed
(RSA 0.63), pLDDT 82 (confident), on a family-1 UGT superposed at RMSD 3.0 Å. So the only variant that
reaches a catalytic subsite is a conservative swap near the acceptor pocket, not within *S. aethiopicum*.
Under the strict "substrate or sugar-donor" criterion, **0 of the interpretable variants fall within
6 Å of the substrate/donor** (I110L's 5.1 Å is to the acceptor subsite); no within-species variant
reaches any subsite.

**Still not covered (acceptable per review):** GAME11 I285V reported **unmapped** (2-oxoglutarate/Fe(II)
dioxygenase — different enzyme class); GAME17's four variants pending its ColabFold model (job 148520).
ESM-2 LLR and cross-Solanum variability **dropped** (not needed for PLOS ONE).

**Tool versions:** Biopython 1.88 (PDBParser, Shrake–Rupley SASA, Tien 2013 max-ASA); tmtools 0.3.0
(TM-align); MAFFT v7.526 (L-INS-i); PyMOL (pymol_render env, cealign used for the earlier pass).
Templates: 6A15 (CYP90B1 + heme + cholesterol), 2C1Z (UGT71G1 + UDP-2F-Glc + kaempferol). Models:
ColabFold AlphaFold2-ptm relaxed rank_001 (GAME* model_3, SGT* model_5), confirmed Solaet3 v1.5 orthologs.

**Reproduce:**
```
conda run -n eggplant-phase1 python scripts/71_game4_shared_sites.py            # numbering + shared sites
conda run -n eggplant-phase1 python scripts/72_structural_variant_mapping_v2.py # heavy-atom map + QC
```

## Option B — recompute pathway statistics by enzyme class (2026-11-03)

Benjamin chose **Option B**: keep SGT1/2/3 but as a separate **UGT80 sterol-GT class**, and recompute
all pathway-level statistics for the **GAME genes only** (GAME1,2,4,6,7,11,18; GAME17 has no 4-taxon
ortholog set so it is absent from the selection supermatrix), with the sterol GTs reported alongside.
`scripts/73_recompute_by_class.py` does the light recomputes (arithmetic on already-computed per-family
outputs); the GAME-only supermatrix re-fit is a HyPhy job on the HTCondor cluster (cluster 148522, selection_env
HyPhy 2.5.29). Outputs: `Table_P1_selection_by_class.tsv`, `Table_P1_partition_null_by_class.tsv`,
`Table_P1_macrocarpon_substitutions_by_class.tsv`, `Table_P1_optionB_old_new.tsv`.

**(1) Combined selection (per-family BUSTED/RELAX p-values aggregated; HMP = unweighted harmonic-mean
p, Wilson 2019; Stouffer one-sided, p clamped to (1e-6, 1-1e-6) for the GAME18 RELAX p=1):**

| test | combined | old (all 10) | new GAME-only (7) | sterol GT (3) |
|------|----------|-------------:|------------------:|--------------:|
| BUSTED | HMP | 0.308 | **0.265** | 0.492 |
| BUSTED | Stouffer p | 0.196 | **0.159** | 0.485 |
| RELAX | HMP | 0.431 | **0.496** | 0.331 |
| RELAX | Stouffer p | 0.959 | **0.987** | 0.400 |

Removing the sterol GTs does **not** create a pathway-wide signal — GAME-only BUSTED and RELAX remain
non-significant; the conclusion (no pathway-wide episodic selection, no relaxation) is unchanged.

**(2) Organ-partition null — GAME units only.** The two clean organ loaders were **SGT2** (fruit branch,
a sterol GT) and **GAME7** (leaf branch). Restricting to the 5 GAME units (chr7 cluster, GAME4, GAME7,
GAME17, GAME18), observed clean = **1** (GAME7, leaf), empirical **P = 0.305** (null mean 0.35), vs the
old 2/8 clean at P=0.129. The sterol GTs are reported separately: SGT2 fruit (clean), SGT1/SGT3 none.
→ The strongest fruit-branch divergence sits in a **sterol** enzyme, not a glycoalkaloid enzyme; among
the GAME genes the partition is not enriched above random.

**(3) *S. macrocarpon*-branch substitutions by class:** total 39 = **35 GAME + 4 sterol GT** (SGT3 3,
SGT1 1, SGT2 0). Within GAME4's 13: positions **220 (L→F) and 337 (N→D) are shared with *S. aethiopicum*
PI 441895** (standing variation; ancestral in anguivi/tomato/potato — see `Table_P1_game4_shared_sites`),
and **76 is recurrent** (macro A→S, Gilo A→P) — so 11 of GAME4's 13 are macrocarpon-specific after
accounting for shared/recurrent sites. ('N337D' corrected from 'N336D', off-by-one.)

**(4) Supermatrix MG94 dN/dS (domesticated vs wild) + BUSTED/RELAX — GAME-only (cluster 148522, DONE).**
The MG94xREV branch-set dN/dS is read from the RELAX baseline fit (test = aeth+macrocarpon domesticates,
reference = wild).

| metric | old (all 10) | new GAME-only (7) |
|--------|-------------:|------------------:|
| dN/dS domesticated (Test) | 0.375 | **0.521** |
| dN/dS wild (Reference) | 0.342 | **0.316** |
| RELAX K / p | 1.008 / 0.957 | **1.040 / 0.825** |
| BUSTED p | 0.040 (Aug, pre-correction) | **0.500** |

GAME-only, the domesticated ω rises to 0.52 (the sterol GTs had diluted the all-10 value to 0.38) but
stays well below 1, and RELAX K≈1.04 (p=0.83) shows the domesticated-vs-wild difference is not
significant — purifying selection, no relaxation. The corrected GAME-only BUSTED is p=0.50 (no episodic
diversifying selection), which also refreshes the stale pre-correction all-10 BUSTED (0.040). HyPhy 2.5.29
(cluster selection_env). JSONs in `results/game_selection/_pathway_GAMEonly/`.

**Tables needing a class column** (artifact task, pending): Tables 3, 5, 6 and Supplementary Data S5, S6
— a column separating GAME genes from the UGT80 sterol GTs. Literature anchors for the reframing:
Ramirez-Estrada et al. 2017 (*Front. Plant Sci.* 8:984) — the four tomato SlSGTs glycosylate sterols
(cholesterol, campesterol, sitosterol, etc.), not glycoalkaloids; Cisneros et al. 2023 (*J. Exp. Bot.*
74(5):1564) — SlSGT1 silencing → dwarfism, reduced fruit, viroid susceptibility. No published work links
these genes to glycoalkaloid levels.

**Tool versions:** HyPhy 2.5.29 (cluster selection_env; RELAX, BUSTED) — local 2.5.101 for reference;
numpy/stdlib for the aggregation. Reproduce: `python scripts/73_recompute_by_class.py` (local);
`condor_submit game_pathway_GAMEonly.sub` (cluster).

## Option B follow-up checks (2026-11-03, round 2)

**(a) Supermatrix BUSTED p=0.040 is NOT in the manuscript/supplementary.** `grep` across
`docs/manuscript/` + `upload_v2/` for the value finds only coincidental F_ST/variance entries
(0.0400, 0.0402, …) in P1S5, never a reported BUSTED p. The manuscript's BUSTED narrative is the
*per-family* GAME4 p=0.012 / q=0.125 (paper1_manuscript.md lines 28, 378, 473), not the concatenated
supermatrix value. The stale 0.040 lives only in the internal `Table_P1_optionB_old_new.tsv`. Safe.

**(b) FACT-CHECK FLAG — manuscript concatenated dN/dS is stale and reversed.** The manuscript (lines
28, 378) states dN/dS "≈0.34 on the domesticated lineages and ≈0.39 on the wild lineages" (domesticated
*lower*). The current chr10-corrected all-10 RELAX MG94xREV fit is **0.375 domesticated / 0.342 wild**
(domesticated *higher*), and GAME-only it is 0.521 / 0.316. So the manuscript sentence is pre-GAME4-
correction and points the opposite direction. The per-branch split (below) decomposes it; **Benjamin to
update the number and its direction in the manuscript pass.**

**(c) Q499R QC — passes, and is already in P1S5.** Site chr9:71,920,281 (A→G, Gln→Arg) in the 54-accession
reseq panel (scratchpad `loci.all.vcf.gz`): ExcHet p=1.0, DP=1384 (in [273,2182]), MQ=59 (≥40),
MQ0F=0 (≤0.10), F_MISSING=0, AC/AN=35/108 (MAF 0.32). **Passes every QC filter**, is NOT in
`organ_qc_fail_positions.tsv`, and IS present in P1S5 (line 844: SGT2, delta 0.457, F_ST_Gilo-Shum
0.354; Gilo 0.595 / Shum 0.138 / anguivi 0.25). So Q499R is not absent from P1S5 and did not fail QC —
the SGT2 within-species sentence is supported. (It is a sterol-GT variant per Option B.)

**(d) Per-branch MG94×REV dN/dS — DONE (FitMG94.bf v0.4, `--type local --lrt Yes`).**
Separate ω per branch, 95% likelihood-profile CI, ω=1 LRT, on the GAME-only supermatrix and again
with GAME4 removed (`Table_P1_perbranch_dnds.tsv`):

| fit | branch | ω MLE | 95% CI | dN | dS | LRT p (ω=1) |
|-----|--------|------:|:------:|---:|---:|---:|
| GAME-only | *S. aethiopicum* | 0.000 | 0 – ∞ | 0.0000 | 0.0000 | 1.00 |
| GAME-only | *S. anguivi* | undef. | 0 – ∞ | 0.0003 | 0.0000 | 0.29 |
| GAME-only | **S. macrocarpon** | **0.358** | **0.236 – 0.508** | 0.0052 | 0.0169 | **0.0011** |
| GAME-only | *S. torvum* | 0.281 | 0.247 – 0.318 | 0.0469 | 0.1932 | <1e-4 |
| GAME-only | Node1 (anc aeth+ang) | 0.866 | 0.644 – 1.125 | 0.0085 | 0.0114 | 0.66 |
| –GAME4 | *S. aethiopicum* | 0.000 | 0 – ∞ | 0.0000 | 0.0000 | 1.00 |
| –GAME4 | *S. anguivi* | 0.000 | 0 – ∞ | 0.0000 | 0.0000 | 1.00 |
| –GAME4 | **S. macrocarpon** | **0.272** | **0.172 – 0.400** | 0.0043 | 0.0181 | 0.0001 |
| –GAME4 | *S. torvum* | 0.280 | 0.246 – 0.317 | 0.0472 | 0.1940 | <1e-4 |
| –GAME4 | Node1 | 0.687 | 0.490 – 0.923 | 0.0071 | 0.0119 | 0.29 |

**Reading (resolves the ω concern):** the elevated two-partition "domesticated" ω (0.52) does NOT come
from *S. aethiopicum* — its terminal branch has **zero substitutions** (dN=dS=0), ω undefined, LRT p=1.00:
no coding change at all. The domesticated signal is entirely *S. macrocarpon* (ω=0.36, p=0.001), and
GAME4 inflates it (macrocarpon ω 0.36 → 0.27 when GAME4 is removed; torvum unchanged at 0.28, as expected
since torvum has no chr10 GAME4). Even *S. macrocarpon*'s ω stays <1 (purifying). *S. anguivi*'s terminal
ω is undefined (dS≈0, a divide-by-zero artifact — near-zero substitutions), not a real elevated value.
So the honest statement for the paper: **the higher domesticated ω is the *S. macrocarpon* branch, driven
partly by GAME4; the *S. aethiopicum* branch shows no coding change.** This also decomposes the stale
manuscript "0.34 dom / 0.39 wild" sentence (flag b): the two-partition pooled summaries are model-specific;
the per-branch MLEs are the clean picture.

Compute note: cluster execute nodes raise "Illegal instruction" on the 2.5.101 build (CPU lacks the
SSE4/AVX the build needs) and selection_env's 2.5.29 is < the 2.5.52 FitMG94 requires, so the two 4-taxon
fits were run on the HTCondor submit node with talia-hyphy (HyPhy 2.5.101). JSONs in
`results/game_selection/_pathway_GAMEonly/*.FitMG94.local.json`.

**Interpretation guardrails (Benjamin, 2026-11-03):** do NOT write (i) "near-frozen / strong purifying
selection" for the *S. aethiopicum* branch — it has ~0 substitutions of any kind, so ω is unestimable;
this is the low-power limitation, branch by branch, not evidence of constraint; (ii) "*S. macrocarpon*
less constrained than wild" — its ω (0.36, CI 0.24–0.51) overlaps *S. torvum* (0.28, 0.25–0.32) and
falls to 0.27 without GAME4; the defensible statement is both strongly purifying and indistinguishable
within error; (iii) any link of the GAME4 macrocarpon contribution to the aBSREL hit — that hit was on
the chr6 paralog subtree (a misanchoring artefact); on the true chr10 GAME4, aBSREL finds nothing. The
GAME4 contribution reflects its 11 *S. macrocarpon*-specific substitutions, nothing more.

## Option B follow-up checks (2026-11-03, round 3)

**(e) GAME18 PI 247828 — R19H/E21D/I23N are real substitutions, NOT a gene-model artefact.** Benjamin's
A3 check. The reference GAME18 protein (Solaet3_12g007260.1) and the PI 247828 ortholog
(Solaetbc2066_12g007160.1) are both **exactly 468 aa, gap-free, 99.4% identical**, same start Met, and
differ at only three positions across all 468 residues — **19 (R→H), 21 (E→D), 23 (I→N)** — with residues
1–18 and 20/22/24 identical:
```
ref  1-25: MQQLPFLYKEKSFTQSLS R R E K I S M
PI247828:  MQQLPFLYKEKSFTQSLS H R D K N S M
                             19  21  23
```
A first-exon / start-codon difference would change the whole N-terminal block or the length; three
isolated point changes in an otherwise identical N-terminus are genuine missense. So R19H/E21D/I23N
stay in the within-species table as real variants (still structurally uninterpretable — pLDDT 31–34,
disordered N-terminus — but real). Caveat: this is a protein-level comparison of the two gene models
(item-10 DIAMOND proteomes); it is decisive against a model artefact because both models agree on start
and length, but PI 247828 genomic DNA is not held locally for the codon-level confirmation.

**(f) Q499R differentiation (from P1S5).** chr9:71,920,281, SGT2 (sterol GT): δ = 0.4573, per-SNP
F_ST(Gilo–Shum) = 0.3536 (p_gilo 0.595, p_shum 0.138, p_anguivi 0.250). Rank **13 of 53** SGT2 SNPs by δ
(top ~25%; SGT2 max δ 0.689). P1S5 carries no per-SNP PBS (PBS is gene-level); the SGT2 **locus** PBS is
PBS_Gilo 0.526 / PBS_Shum −0.072 (fruit-branch; `Table_P1_pbs_standardized.tsv`). So Q499R is a
Gilo-biased, upper-quartile-differentiated SGT2 missense SNP.

## Option B follow-up checks (2026-11-03, round 4 — table edits for supplementary)

**Within-species coding, reported BY CLASS** (`Table_P1_within_species_coding.tsv`, +`enzyme_class` column):
- **GAME genes:** 72 comparisons (8 genes × 9 accessions), 2 excluded (GAME4/PI247828 = chr8-paralog hit;
  GAME1/PI441899 = truncated model), **70 evaluable, 67 identical, 3 differing** (GAME4/PI441895 7 aa;
  GAME7/PI247828 2 aa; GAME18/PI247828 3 aa).
- **Sterol GTs:** 27 (3 × 9), **18 identical, 9 differing** — SGT2 in every accession, because the
  reference carries the rare alleles at both variable sites (derived K306, ancestral Q499), not because
  SGT2 varies more than the GAME genes.

**Table edits applied (repo + staged copies consistent):**
1. `Table_P1_locus_anchoring_audit.tsv` — GAME17 and GAME18 verdicts changed to "orthology by sequence
   similarity; neighbourhood not syntenic (tomato chr4 / chr5); single-copy, expressed". The other eight
   stay confirmed-syntenic. Matches the text: their orthology rests on similarity, not synteny.
2. `Table_P1_within_species_variants.tsv` — E306K note → "derived K 0.31 Gilo / 0.12 Shum / 0.00 anguivi;
   δ 0.19, F_ST 0.080 (P1S5); weakly differentiated" (was the wrong "top fruit-branch locus"); Q499R source
   → "54-accession reseq panel (P1S5, passes QC)" with "derived R 0.60 Gilo / 0.14 Shum / 0.25 anguivi;
   δ 0.46, F_ST 0.354"; the two GAME1 PI441899 rows (truncated model) removed. GAME18 rows carry the
   gene-model-verified-real note.
3. `Table_P1_within_species_coding.tsv` — added `enzyme_class` (GAME / sterol_GT(UGT80)).

All nine manuscript-pass tables + the redrawn figure are staged in `docs/manuscript/manuscript_pass_tables/`
with `MANIFEST.txt` (rows + md5 + the by-class summary).

## Fig 7c redraw

**(g) Fig 7c (= `Fig10_game_selection_summary`, panel c) redrawn.** `scripts/26_game_selection_figure.py`
panel C changed from the pooled domesticated-vs-wild bars to **per-branch ω + 95% likelihood-profile CI**:
*S. torvum* (wild) 0.28 (0.25–0.32), *S. macrocarpon* 0.36 (0.24–0.51), *S. macrocarpon* −GAME4 0.27
(0.17–0.40); *S. aethiopicum* and *S. anguivi* marked "not estimable (≈0 substitutions)" in-panel.
Panels a/b unchanged; same figsize (7.4×5.4), 300 dpi, same PDF/PNG/TIFF outputs; source data updated to
the per-branch values in `results/source_data/Fig10_selection_summary.csv`. Caption (Benjamin's pass)
should state ω=1 is the neutrality line and that the two unestimable branches reflect low power, not
constraint.

## Atlas-plant genotype assignment (cluster 148513, DONE 2026-11-03) + GAME17 unmapped

RNA-seq genotyping of the tissue-expression atlas plant (10 runs concatenated, bwa mem single-load,
bcftools mpileup/call at the 54-accession reseq-VCF sites, DP>=10; cluster 148513, ~4.5 h bwa mem).
Output: 3,585,316 sites called, **16,806 at DP>=10** (16,781 biallelic used). Concordance + PCA vs the
panel (`scripts/75_rna_genotype_concordance.py`; `Table_P1_atlas_genotype_assignment.tsv`,
`Table_P1_atlas_concordance_per_accession.tsv`, `Fig_P1_atlas_genotype_pca.{pdf,png}`).

**VERDICT: INCONCLUSIVE — the atlas plant cannot be confidently assigned to Gilo or Shum.**
- Mean homozygous-site concordance: Gilo 0.334, Shum 0.338, anguivi 0.307 — **Shum–Gilo diff +0.004,
  Welch t = 0.50** (not significant); the two groups' concordance distributions overlap almost entirely.
- k-NN vote **flips with k** (top-5 Shum, top-10 tied, top-15 Gilo, top-20 Shum) — no stable call.
- PCA does **not** separate Gilo from Shum (they overlap in the main cluster); the apparent "Shum" lean
  in the centroid distance is an artefact of a few high-variance Shum outliers pulling the Shum centroid
  toward the plant, which actually sits at the edge of the mixed main cluster (see figure).
- This is consistent with the paper's own modest Gilo–Shum differentiation (genome-wide F_ST 0.17) and
  with RNA-genotype het-undercalling (allele-specific expression). For the manuscript: report the atlas
  plant's group from its source/collection metadata, not from this genotype, and state that the RNA
  genotype could not resolve it. (My first read of this as "Shum" was an over-read of a thin margin /
  outlier-skewed centroid; corrected here.)

**GAME17: UNMAPPED.** The ColabFold model (job 148520) did not complete, so GAME17's four
organ-segregating missense variants are not structurally mapped. GAME17 is reported as unmapped
(acceptable per plan); it is also absent from the 4-taxon selection supermatrix (no macrocarpon/torvum
ortholog), so it carries no per-family or per-branch dN/dS.

### Independent confirmation — 4-tissue subsample (cluster 148528, 2026-11-04)
One run per tissue (leaf SRR8640119, fruit SRR8640171, flower SRR8640173, root SRR8640170), same
pipeline; 1,191 DP>=10 biallelic sites (vs 16,806 for the full 10-run set 148513). Result: **still
INCONCLUSIVE.** Shum-Gilo conc_homo diff +0.011 (Welch t=1.28, n.s.); the five closest accessions are
all Shum and the single closest (SAMN10986308, Shum) is the same one that tops the full run, so there is
a weak, consistent Shum lean on nearest-neighbour/IBS — but it is not significant, and the PCA centroid
call flips to Gilo (centroids skewed by Shum outliers, as before). By the pre-set rule (confident only if
the plant falls clearly within a group), the plant does NOT fall clearly within either, so the verdict is
**unassigned**, with an optional footnote that it weakly resembles Shum. The neutral manuscript label
("a single S. aethiopicum genotype, cultivar group not recorded") stands. Tables: *_4tissue.tsv.

## Gene-family-survey additions (adapted from Cunninghamia SWEET paper), 2026-11-04

**#1 Chromosome map** (`scripts/76_chromosome_map.py` -> `Fig_P1_locus_map.png` 600 dpi, `Table_P1_locus_coordinates.tsv`).
One panel per species, chromosomes 1-12 to scale; GAME genes (blue) vs UGT80 sterol GTs (orange),
silent chr8 GAME4 copy as an open marker; chr7 GAME cluster + chr6 SGT1 array annotated; a chr7
cluster zoom-inset gives true kb spacing. 54 loci. Confirms: chr7 GAME1/2/6/11 cluster (97.45-97.96 Mb,
two tandem pairs: GAME2+GAME11 at ~97.45-97.51, GAME6+GAME1 at ~97.94-97.95), chr6 SGT1 tandem array
(5 copies, 4.07-4.19 Mb, ~30 kb spacing), chr10 GAME4 (77.05 Mb) vs silent chr8 copy (9.91 Mb), GAME17
(chr7 9.33 Mb) and GAME18 (chr12) in their positions, GAME2-extra in torvum chr10, GAME6-extra in
macrocarpon chr4. Tool: Python/matplotlib + samtools faidx.

**#3 Protein features for Table 3** (`scripts/77_protein_features.py` -> `Table_P1_protein_features.tsv`;
hmmscan --cut_ga vs Pfam-A, seqkit lengths). The Pfam domain splits the families cleanly:
- **CYP (p450, PF00067):** GAME4 chr10 (482 aa, 96%), **GAME4 chr8 copy (488 aa, p450 96% - INTACT**,
  same coverage as the functional chr10 copy -> "not detectably expressed, structurally intact"), GAME6
  (516 aa, 93%), GAME7 (518 aa, 89%).
- **2OGD (DIOX_N + 2OG-FeII_Oxy):** GAME11 (341 aa).
- **UGT family-1 (Glyco_transf_N + UDPGT, PF00201):** GAME1 (554), GAME2 (502), GAME17 (466), GAME18 (468)
  - the GAME glycoalkaloid glycosyltransferases.
- **sterol GT (Glyco_transf_28 PF03033 + EryCIII-like_C):** SGT1 (624), SGT2 (624), SGT3 (670) - a
  DIFFERENT Pfam domain from the GAME UGTs' UDPGT, independent support for the sterol-GT reclassification.
All 12 proteins have complete domain architecture. (Not done: BLASTP %identity to characterised tomato/
potato/Arabidopsis references for CYP subfamily - the tomato/Arabidopsis proteomes are not held locally;
the Pfam assignment is definitive for the family question. CYP subfamilies from the existing Table 3
annotation, e.g. GAME4 = CYP88B1.)
Tool versions: HMMER hmmscan 3.x (--cut_ga), Pfam-A (~/.myconote/dbs/pfam); seqkit; matplotlib.

**#2 Synteny + duplication type** (`scripts/78_synteny_duplication.py` -> `FigS09_all_loci_synteny.png`,
`Table_P1_synteny_duplication.tsv`). Replaces the GAME4-only S9 Fig with an all-11-loci micro-synteny:
for each S. aethiopicum locus, the +/-15 flanking genes coloured by their tomato-ortholog chromosome
(GFF sollyc4.0_ID), GAME4 chr10 + chr8 first. **Syntenic = the focal gene's own tomato-ortholog
chromosome matches its neighbourhood's.** Result: GAME4 chr10 syntenic to tomato chr12; **GAME4 chr8 copy
NOT syntenic (carries the chr12 best-hit tag but sits in a tomato-chr8 neighbourhood -> transposed
paralog)**; GAME1/2/6/7 + SGT1/2/3 syntenic; GAME17 (focal tom chr7 vs neighbourhood chr4) and GAME18
(focal chr2 vs neighbourhood chr5) NOT syntenic (orthology by sequence similarity); GAME11 has no tomato
tag but sits in the chr7 syntenic block. Duplication class (MCScanX duplicate_gene_classifier, within
each genome; DIAMOND 2.1.24 self-search --more-sensitive -e 1e-10): **GAME4 chr10 vs chr8 = dispersed**
(both coded 1 -> transposed); **SGT1 chr6 array = tandem + proximal** (g003180/003190 tandem,
g003140/003160/003210 proximal); **GAME6 macrocarpon extra = dispersed** (chr4 vs chr7); **GAME2 torvum
extra = dispersed** (chr10 vs chr7). (Full cross-genome MCScanX collinearity to tomato ITAG4.0 not run:
tomato genome not held locally; per-gene tomato-ortholog chromosome taken from the annotation's sollyc4.0
tag. S. melongena Gui5 is available if a cultivated-relative synteny plot is wanted.) Tools: DIAMOND
2.1.24, MCScanX, matplotlib.

**#4 Targeted promoter scan** (`scripts/79_promoter_scan.py` -> `Table_P1_promoter_motifs.tsv`).
2 kb upstream (start codon, strand-aware via bedtools/samtools faidx, truncated at the nearest upstream
gene), exact-core regex both strands: GCC-box AGCCGCC (GAME9/ERF, Cardenas et al. 2016), G-box CACGTG
(MYC2); 1000 dinucleotide-preserving shuffles (Altschul-Erikson) for the null. 14 promoters (chr10 GAME4
x3 + chr8 copy x4 + 7 reference GAME in aeth). **Result: neither motif occurs in ANY GAME4 promoter -
GCC-box 0/7, G-box 0/7 (both chr10 and chr8, all four species), and near-absent in the reference GAMEs
(one non-significant G-box each in GAME1 p=0.08 and GAME18 p=0.43).** So GCC-box/G-box presence is
consistent by copy (both lack them) and does NOT explain the chr8 silencing. Caveat: exact-core regex is
stringent; a PWM/FIMO scan (MEME not installed locally) would catch degenerate sites. SNP-overlap step
not run. Tools: bedtools, samtools, Python (dinuc shuffle).

Tool versions (this batch): Python/matplotlib; samtools (busco_env); DIAMOND 2.1.24; MCScanX +
duplicate_gene_classifier (eggplant-phase1); HMMER 3.4 hmmscan --cut_ga vs Pfam-A; seqkit v2.13.0;
bedtools (phylo_env).

**Decision (Benjamin, 2026-11-04): #4 promoter scan EXCLUDED from the manuscript and the upload package.**
The exact-core scan is underpowered (a 7-bp core like AGCCGCC is expected ~0.1-0.2 times per 2 kb promoter
by chance, less in AT-rich promoters, so zero is the expected count, not an informative absence); no
degenerate-site (FIMO/PWM) scan was run; and the motifs are absent from BOTH copies so cannot explain the
expression difference. Script 79 + Table_P1_promoter_motifs.tsv stay in the repo as an internal record
only. The GAME4 section stays: the chr8 copy is intact and syntenically displaced; why it is silent
remains open.

### #2 synteny — method statement + MCScanX/tomato confirmation (2026-11-04, per Benjamin)

**Method (for Methods section):** per-locus tomato-chromosome assignment by the **flanking-window method**
(the tomato-ortholog chromosome of the +/-15 genes on either side, read from the annotation's
`sollyc4.0_ID` tags — the same method as the GAME4 anchoring audit), **confirmed by a formal MCScanX
collinearity analysis against tomato ITAG4.0**. Figures drawn in matplotlib (TBtools-II, which the
reference paper used, is a GUI-only Java app with no headless mode; the drawing tool does not affect the
synteny determination). JCVI was not used.

**MCScanX confirmation** (`scripts/80_mcscanx_tomato_confirm.py`, `Table_P1_mcscanx_tomato_confirm.tsv`):
tomato ITAG4.0 proteins + GFF3 (Sol Genomics FTP, ITAG4.0_release; no genome FASTA needed) + S.
aethiopicum; DIAMOND blastp all-vs-all (--more-sensitive -e 1e-10 --max-target-seqs 5, 119,751 aeth<->
tomato inter-genome hits); MCScanX defaults (-s 5 -m 25). **All 12 loci AGREE with the flanking-window
calls — no disagreements:**
- 8 single-copy loci are collinearity anchors in a tomato block matching the flanking-window chromosome:
  GAME4 chr10 -> tomato chr12 (block 795, 191 anchors), GAME1/2/6/11 -> chr7 (block 598), GAME7 -> chr7
  (block 597, 406 anchors), GAME18 -> chr5 (block 879), SGT2 -> chr9 (block 716), SGT3 -> chr4 (block 821).
- 3 loci whose focal gene is not an individual anchor, but whose REGION is in the expected tomato block:
  **GAME4 chr8 copy** -> region in tomato-chr8 block 659 (and aeth chr8<->chr12 paralogy, block 642),
  NOT the tomato-chr12 block of the true GAME4 -> confirms it is the transposed/displaced paralog;
  **GAME17** -> region in tomato-chr4 block 13 (29 anchors), while its named ortholog is tomato chr7 ->
  confirms orthology by sequence similarity, not synteny; **SGT1** -> region in tomato-chr6 block 527,
  the tandem-array copies not being individual anchors (standard for tandem duplicates).
Block IDs added to Table_P1_synteny_duplication.tsv part A. The flanking-window S9 Fig stands (the two
methods agree, so no overlay needed). Tools: DIAMOND 2.1.24, MCScanX, tomato ITAG4.0.
