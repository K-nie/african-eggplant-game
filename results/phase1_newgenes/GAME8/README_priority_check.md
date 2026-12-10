# GAME8 priority check — is the low-expression aeth ortholog decaying, misassigned, or neither?

**Question.** The aeth GAME8 ortholog (Solaet3_06g020000, Solyc06g061027 synteny,
pangenome 6 TPM) is far lower-expressed than its adjacent 25R paralog (020010, Solyc06g061023, 932 TPM).
Does this look like **(a)** decay of a down-regulated ortholog after the paralog took over expression, **(b)**
misassignment, or **(c)** unresolved? Run 2026-11-13, before the pangenome extension.

**Verdict: neither (a) nor (b).** Misassignment is ruled out (synteny + tree). Decay is not supported: the
ortholog is fully intact (ORF, P450 domain, 25R loop), its "aeth substitutions" are mostly segregating
polymorphism not lineage-fixed change, and — decisively — **in macrocarpon the orthologous copy is the
dominant one (2538 TPM)**, so the 061027 ortholog is a fully functional, highly-expressible gene whose low
expression is **aeth-specific**. The picture is a **retained intact tandem duplication with species-specific
expression partitioning**, not ortholog decay.

## 1. Ortholog identity — confirmed by synteny AND tree (misassignment ruled out)
**Synteny (collinear block, Solaet3 GFF vs tomato ITAG4.0).** Tomato carries the tandem pair
Solyc06g061023 (36.705 Mb) — Solyc06g061027/GAME8 (36.715 Mb), flanked by 061020 (up) and 061030 (down).
The aeth chr6 block reproduces it exactly: **061020 (Solaet3_06g019990) — 061027 (020000) — 061023 (020010)
— 061030 (020060)** (the two tandem copies are locally inverted vs tomato, both present). So Solaet3_06g020000
sits in the GAME8 collinear position and carries the 061027 tag → it **is** the GAME8 ortholog; 020010 is the
061023 paralog.
**Tree (`results/phase1_anchor/GAME8_tree.*`).** 020000 falls in a **UFBoot-99** clade with the other species'
061027 orthologs (ang 020190/020210, mac 018390); the paralogs sit apart. The earlier "SmGAME8-25R groups
nearest 020010" placement is at UFBoot 49–58 (unresolved) and does not override the synteny+tree ortholog call.

## 2. Ortholog integrity — fully intact (argues against decay)
- **ORF:** 1,533 nt / **510 aa**, starts M, single terminal stop, **no internal stop**, multiple of 3.
- **Pfam (hmmscan --cut_ga, Pfam-A):** complete **P450 domain PF00067, hmm 25–460 / 462** (iE 4.1e-92) —
  identical span to the paralog. No truncation or domain loss.
- **25R loop (the stereochemistry determinant):** present and full-length — aeth 020000 = `ARNERNPSKTGR`
  (vs SmGAME8-25R `SRNEQNPSKTGR`, two conservative differences; paralog 020010 = `ARNEQNPSKTGR`; tomato 25S
  has no loop). The ortholog retains the 25R determinant → functional-type enzyme, not a pseudogene.

## 3. The 11 "aeth-branch substitutions" — mostly segregating, not lineage-fixed decay
Fitch on the 4-taxon orthoset flagged 11 aeth-branch changes. Scored against the 9 extra S. aethiopicum
genomes, the paralog, and both references (`GAME8_aeth_substitutions_audit.txt`):

| residue | anc>aeth | anguivi | mac | tor | paralog | SmGAME8-25R | derived in 9 accessions | class |
|---|---|---|---|---|---|---|---|---|
| **305** | G>V | G | G | G | G | G | **9/9 (FIXED)** | **genuine aeth-lineage-fixed private change** (outside the loop) |
| 114 | L>V | L | L | V | V | V | 9/9 | fixed, but = functional state (shared tor/paralog/SmGAME8; ang+mac divergent) |
| 493 | F>L | F | F | L | L | L | 8/9 | functional state shared with tor/paralog/SmGAME8 |
| 498 | K>R | K | K | R | R | R | 8/9 | functional state shared with tor/paralog/SmGAME8 |
| 56,78,83,126,131,168,175 | 7 sites | (ancestral) | (ancestral) | derived | derived | derived | **1/9 (segregating)** | reference + PI441899 carry the minor allele shared with tor/paralog/SmGAME8; the other 8 accessions match ang/mac |

- **anguivi shares none** of the 11 (all "aeth-terminal" by pairwise definition) — but so does macrocarpon; the
  real signal is the aeth reference tracking the functional SmGAME8-25R/torvum/paralog state, not aeth-private change.
- **Only 1 of 11 (305 G>V) is a true S. aethiopicum-lineage-fixed private change**, and it lies outside the 25R loop.
- **7 of 11 are segregating within S. aethiopicum** — only the Solaet3 reference and PI441899 (the accession
  100 % identical to the reference) carry the aeth-reference allele; 8/9 accessions carry the ancestral state.
  The reference happens to carry the SmGAME8-25R/paralog-like allele at these sites.
- Net: the aeth ortholog carries **almost no fixed degenerative load**; its apparent divergence is standing
  polymorphism captured by a single reference allele.

## 4. Expression — hand-off is aeth-specific, NOT lineage-wide (the decisive point)
**Pangenome max TPM, ortholog (061027) vs paralog (061023):**
| species | ortholog | paralog | dominant copy |
|---|---|---|---|
| aeth | 020000 = **6.4** | 020010 = **932.5** | paralog (≈146×) |
| ang | 020190/020210 = 15 / 57 | 020200/020220 = **174** / 30 | paralog-leaning |
| **mac** | 018390 = **2538.3** | 018400 = 208.5 | **ortholog (≈12×)** |
| tor | 019490 = 147 | cluster max 019410 = 405 | paralog-leaning |

**macrocarpon expresses the orthologous copy as the dominant one (2538 TPM)** — proof that the 061027 ortholog
is a fully expressible, functional gene. The low aeth ortholog expression is therefore a **species-specific
expression difference**, not a lineage-wide hand-off or a sign that the ortholog is dead.

**Atlas per-tissue TPM (aeth only; salmon on aeth CDS):** ortholog 020000 near-silent everywhere (leaf 0.04,
**fruit 2.98 (max 5.2)**, flower 0.79, root 0); paralog 020010 much higher (leaf 2.4, **fruit 20.5 (max 37)**,
flower 26 (max 51), root 0). In the sampled aeth cultivar the paralog carries GAME8 expression, biased to
fruit/flower; the ortholog's small residual is also fruit-biased.

## 5. Constraint — per-branch ω elevated on aeth, but a polymorphism artifact (no true relaxation)
- **Per-branch ω (codeml free-ratio):** aeth ortholog branch **ω = 3.52** (dN 0.0096, dS 0.0027); every other
  branch purifying (ang 0.13, mac 0.59, tor 0.34, internal 0.31). aBSREL baseline agrees (aeth ω = 3.87).
- **RELAX, aeth branch as test:** **K = 3.65, p = 0.011 → INTENSIFICATION, not relaxation** (K>1). So there is
  **no relaxed-constraint signal** on the low-expression ortholog — if anything the opposite.
- **Caveat that governs the reading:** both the elevated ω and the significant K rest on the aeth reference's
  excess nonsynonymous changes, and §3 shows **7 of 11 are segregating** (reference minor allele). dN/dS on a
  single allele conflates polymorphism with divergence, so the branch-model signal is **inflated by within-species
  polymorphism** and is not reliable evidence of branch-specific selection. The defensible statement: **constraint
  is NOT relaxed on the aeth ortholog; the apparent intensification is a polymorphism-in-divergence artifact.**

## 6. Interpretation
- **(b) misassignment — RULED OUT.** Synteny (collinear 061020–061027/061023–061030 block) and tree (UFBoot-99
  with the other 061027 orthologs) both confirm 020000 is the GAME8 ortholog.
- **(a) decay of a down-regulated ortholog — NOT SUPPORTED.** The ortholog is intact at every level (full ORF,
  complete P450 domain, intact 25R loop), carries essentially no fixed degenerative load (1/11 fixed private
  change, 7/11 segregating), shows no relaxed constraint (RELAX K>1, and the ω elevation is a polymorphism
  artifact), and — decisively — **is the dominant copy in macrocarpon (2538 TPM)**, so it is not a lineage-wide
  dying gene.
- **Best description:** a **retained, intact tandem duplication** (061027 ortholog + 061023 paralog), both
  25R-functional, with **species-specific expression partitioning** — paralog-dominant in aeth (and partly
  ang/tor), ortholog-dominant in mac. The low aeth ortholog expression is a regulatory/cultivar-level
  difference, not decay or misassignment.
- **Residual uncertainty:** the single reference allele leaves the aeth branch-model ω formally elevated
  (polymorphism-confounded); a population dN/dS (using the 9 accessions as alleles) would settle it cleanly,
  and the atlas is one aeth cultivar (fruit/stage RNA-seq would confirm the ortholog's fruit-bias). Neither
  changes the verdict: intact ortholog, aeth-specific down-regulation, not decay.

## Files
`GAME8_aeth_substitutions_audit.txt` (per-site states + segregation), `GAME8.codeml_freeratio.out` (per-branch
ω), `GAME8.RELAX_aethonly.json` + `.log` (RELAX aeth-test), `GAME8_25R25S_scoring.txt` (loop), Pfam domtbl in
scratch. Script: `scripts/phase1_newgenes/game8_subs_segregation.py`.
