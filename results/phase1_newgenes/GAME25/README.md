# GAME25 — syntenic absence (a gene–chemistry match)

**Result.** GAME25 is **absent at its syntenic position in all four S. aethiopicum-clade genomes**
(S. aethiopicum, S. anguivi, S. macrocarpon, S. torvum). This is chemically meaningful, not a
failure to anchor: GAME25 is the short-chain dehydrogenase/reductase (3β-HSD) that in tomato reduces
the Δ5 double bond to make the *saturated* alkaloid tomatine (Sonawane et al. 2018, PMC6003347). The
eggplant-clade and its relatives make *unsaturated* solasodine-type alkaloids (solasonine, solamargine)
that **retain the Δ5 double bond** — exactly the bond GAME25 would reduce. Enzyme absent ↔ double bond
retained. Run 2026-11-08.

## Identity (how GAME25 was pinned down)
- Sonawane 2018 names GAME25 = **Solyc01g073640** (ITAG2.4, chr1), a 259-aa SDR. That ID is **absent
  from ITAG4.0**. Protein fetched from UniProt **A0A3Q7F0H4** ("yfe37", 259 aa) → `GAME25_ref.faa`.
- Gene tree (`results/phase1_anchor/GAME25_tree.*`): the GAME25 ref is sister to tomato **chr3
  Solyc03g095970** (UFBoot 99) — so GAME25's ITAG4.0 locus is Solyc03g095970 (chr3), the ITAG2.4 chr1
  ID being a pre-4.0 placement. The eggplant chr1 best-hits (027320/027360-groups, ~75 %) tag by synteny
  to tomato **Solyc01g091660** — a GAME25 **paralog**, NOT GAME25. Best-hit alone would have mis-called
  that paralog as GAME25 (the GAME7 trap).

## Syntenic absence — method & evidence
Tomato GAME25 (Solyc03g095970) sits between flankers **Solyc03g095960** (up) and
**Solyc03g095973/095977** (down). Both flankers are present and **collinear** in all four genomes
(tomato chr3 ↔ eggplant chr5 in aeth/ang/mac; chr3 in torvum):

| genome | up-flanker (095960) | down-flanker (095973/7) | GAME25 (095970) in between |
|---|---|---|---|
| aeth | Solaet3_05g015570 | Solaet3_05g015520 | **absent** |
| ang | Solang8_05g017170 | Solang8_05g017230 | **absent** |
| mac | Solmac3_05g016990 | Solmac3_05g017030 | **absent** |
| tor | Soltor1_03g013820 | Soltor1_03g013850 | **absent** |

- **No annotated gene** in any genome carries the GAME25 tag `sollyc4.0_ID=Solyc03g095970` (0 of 4).
- The genes *between* the flankers are unrelated (ubiquitin ligase PRT1, zinc finger, Ulp1 protease,
  PPR) — none an SDR/3β-HSD.
- **tblastn of the 259-aa GAME25 protein against the genomic syntenic interval = 0 hits (e<1e-5)** in all
  four genomes (aeth chr5:18.67–19.01 Mb; ang chr5:22.47–22.76; mac chr5:24.97–25.28; tor chr3:55.74–57.00).
  No gene, no fragment, no pseudogene remnant → clean **deletion/absence**, not a degraded pseudogene.

## Robustness checks (2026-11-08)
- **(a) No assembly gap.** The syntenic interval is **fully assembled, N = 0**, in all four genomes
  (interval length aeth 335,865 bp; ang 276,279; mac 290,702; tor 863,174; tomato GAME25 span ≈ 96,770 bp).
  So "no hits" means a real deletion, not an unsequenced gap.
- **tblastn toolchain re-verified.** The first tblastn used an older BLAST (2.6.0, eggplant-phase1) against
  a v5 database built by BLAST 2.17 — a silent version mismatch. **Re-run with a matched BLAST+ 2.17
  toolchain (makeblastdb + tblastn): still 0 GAME25 hits in all four syntenic intervals**, while a
  **positive control** (genome-wide tblastn in S. aethiopicum) correctly recovers the ~75 % chr1 paralog
  (chr1 ~95.3 Mb, 75.4 %/74.5 %) — so the search works and the interval genuinely lacks GAME25.

## Dating the loss — eggplant-lineage-specific (check b)
| species | GAME25 (high-identity ortholog) | evidence |
|---|---|---|
| tomato (S. lycopersicum) | **present** | ref best-match Solyc03g095970, 89.6 % |
| potato (S. tuberosum) | **present (2 copies)** | Soletu1_01g019230 **94.2 %**, Soletu1_03g007040 **90.7 %** (full-length) |
| S. aethiopicum / anguivi / macrocarpon / torvum | **absent** | syntenic deletion, tblastn 0, no gaps (above) |
| S. melongena (common eggplant, Gui5 GCA_054833465) | **absent** | genome-wide tblastn: only the ~75 % paralog, no ≥90 % GAME25 |

So GAME25 is retained in **tomato and potato** but **lost in the eggplant lineage** (the S. aethiopicum
clade *and* common eggplant S. melongena) — a loss that postdates the split from the tomato/potato lineage
and predates the aethiopicum-clade radiation (shared with melongena → **relevant to the common-eggplant
Phase-4 comparison**). The eggplant chr1 SDR that best-hits GAME25 is the Solyc01g091660 paralog, present
in all.

## For the paper (one paragraph) — nuanced by the potato result
GAME25 is absent at its syntenic locus across the S. aethiopicum clade, including the outgroup
S. torvum, and in common eggplant (S. melongena); it is retained in tomato and potato. Its tomato
function (Δ5 reduction → saturated tomatine) is precisely the step that does not occur in these species,
whose solasodine-type alkaloids keep the Δ5 double bond. **But potato keeps GAME25 (two 90–94 % copies)
while also making Δ5-unsaturated solanidine-type alkaloids** — so GAME25 loss is *one* route to retaining
the Δ5 bond in the eggplant lineage, not a universal determinant (potato maintains the same bond by a
different means). The eggplant-specific loss is therefore a lineage-specific gene–chemistry concordance,
not a pan-Solanum rule. The absence is real (fully assembled interval, matched-toolchain tblastn), not a
missing
annotation. (The eggplant chr1 SDR that best-hits GAME25 is the Solyc01g091660 paralog, not GAME25.)

## Tool versions
UniProt REST (A0A3Q7F0H4); DIAMOND 2.1.10; MAFFT --auto; IQ-TREE3; samtools faidx; GFF `sollyc4.0_ID`
synteny tags. **tblastn: the loss-confirming re-verification used matched Homebrew BLAST+ 2.17**
(`/opt/homebrew/bin/{makeblastdb,tblastn}`) after a v4/v5 db mismatch was caught with the older
miniconda `eggplant-phase1` tblastn 2.6.0 (which cannot read a v5 db built by 2.17) — the 0-hit result and
the positive control both come from the 2.17 toolchain.

## Checks requested (resume 2026-11-09) — both satisfied
- **(a) No assembly gap + length vs tomato:** confirmed above (§Robustness) — N=0 in all four; interval
  lengths aeth 335,865 / ang 276,279 / mac 290,702 / tor 863,174 bp vs tomato GAME25 span ≈ 96,770 bp.
- **(b) Potato + S. melongena, to date the loss:** confirmed above (§Dating) — potato **retains** GAME25
  (Soletu1_01g019230 94.2 %, _03g007040 90.7 %, full-length); *S. melongena* (Gui5) **lacks** it. Method
  nuance: the melongena and potato checks were **genome-wide** tblastn, not restricted to the collinear
  interval. For melongena this is strictly stronger (genome-wide absence ⊇ syntenic absence). For potato
  the two 90–94 % full-length hits (chr1 + chr3, matching tomato's chr3 GAME25) establish retention; a
  strict syntenic-interval confirmation in potato was not run (not needed for the retained/lost dating).
