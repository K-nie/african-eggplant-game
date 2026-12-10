# E8 — Phase 1 (PLOS Genetics upgrade): a fruit-ripening 2-ODD with NO clean 1:1 ortholog

**What & why.** E8 (tomato Solyc09g089580, a ripening-associated 2-oxoglutarate/Fe(II) dioxygenase) is one of
the two fruit-detox 2-ODDs reviewers expect alongside GAME31. Unlike GAME31 it does **not** resolve to a
clean ortholog in the eggplant clade: it sits inside a large chr9 2-ODD expansion that both tomato and the
eggplant lineage elaborated independently. This README records the finalised **no-clean-1:1-ortholog** call
and why E8's selection test is deferred to the pre-specified "with and without E8" Phase-2 design. Run 2026-11-09.

## Inputs / tool versions
- Four study GFF3s (inline `sollyc4.0_ID`); tomato ITAG4.0; E8 reference `E8_ref.faa` (Solyc09g089580, 364 aa).
- Gene tree `results/phase1_anchor/E8_tree.*` (DIAMOND 2.1.10 hits → MAFFT → IQ-TREE3, 1000 UFBoot;
  outgroup Solyc03g095900).
- Pangenome TPM + atlas plant (cultivar group not recorded) organ RNA-seq (as in the GAME31 README).

## 1. Anchoring — NO clean 1:1 ortholog (tree + synteny agree)
**Tree.** Tomato E8 (Solyc09g089580) falls at the base of the eggplant chr9 2-ODD array, weakly sister to
**Soltor1_09g024470** (UFBoot 74). Its tomato neighbours 089730 / 089760 / 089690 are **interspersed among
eggplant subclades** — i.e. the eggplant chr9 2-ODDs are co-orthologs of E8's neighbours, not of E8. The
DIAMOND best hit (Solaet3_09g023240) tags Solyc09g089730, **not** E8 — a best-hit trap.

**Synteny (genome-wide `sollyc4.0_ID` scan for Solyc09g089580):** only one gene per genome carries the E8
tag, and in aeth/ang it is a **multi-locus collinear block** tag, not a 1:1 assignment:

| species | gene carrying the E8 tag | tag content | max TPM (pan \| atlas) |
|---|---|---|---|
| aeth | Solaet3_09g023180 | Solyc03g095907, **089580**, 095900, 089700 (multi) | 6.2 \| 3.7 |
| ang  | Solang8_09g024640 | Solyc03g095907, **089580**, 095900, 089700 (multi) | 10.5 \| – |
| mac  | **none** | — (E8 tag absent genome-wide) | — |
| tor  | Soltor1_09g024470 | Solyc03g095907, **089580** (cleanest) | 0.6 \| – |

So E8 is embedded in a multi-locus 2-ODD block in aeth/ang, present as a single near-silent cleanest copy in
tor (024470, the tree sister), and **absent (0 E8-tag genes) in macrocarpon**. No 4-taxon 1:1 orthoset exists.

## 2. The chr9 2-ODD array is a large lineage-specific expansion
Genes tagging the tomato E8 neighbourhood (Solyc09g089690/089700/089730/089760) number **aeth 21 / ang 20 /
mac 21 / tor 19** — a ~20-gene 2-ODD cluster in every eggplant genome, expanded independently of tomato's own
E8-neighbour expansion. E8 proper is one (lost, in mac) element of this churning array, which is exactly why
best-hit or single-tag anchoring cannot isolate it.

## 3. Expression — low and scattered, no dominant copy
Every E8-tagged / E8-adjacent copy is lowly expressed (E8-tag genes 0.6–10.5 pangenome TPM; the array copies
sampled in the tree max 109 TPM in tor, mostly <30). Consistent with E8 being **fruit-ripening-specific** and
the atlas plant RNA-seq being leaf/vegetative-heavy — the same flag as GAME31; a fruit-peel/stage RNA-seq
follow-up is needed to speak to E8-region expression.

## 4. Selection — NOT PERFORMED (no identifiable orthoset)
E8 cannot be represented by a clean 4-taxon ortholog set (tor has the only clean E8-syntenic copy; mac has
none; aeth/ang carry only multi-tag block members). Running HyPhy on a non-orthologous mixture of array
paralogs would be misleading, so **no BUSTED/RELAX/aBSREL is reported for E8**. This is precisely the case
Pre-specified: **Phase-2 class comparison is run with and without E8** (2026-11-08 decision). The
"largest single-copy subclade" array rule yields only E8-neighbour (089760) orthologs, i.e. not E8 — so a
proxy test would not be an E8 test and is not run.

## 5. Turnover contribution (for Phase 1b)
E8 contributes a **periphery (detox) loss in macrocarpon** (E8 tag present in tomato, aeth, ang, tor; absent
in mac) plus the large chr9 2-ODD array expansion. In the tomato-rooted Phase-1b recount E8 is scored
conservatively as a partial/ambiguous ortholog: present (multi-tag) aeth/ang/tor, lost mac — a detox
within-clade loss, parallel in spirit to GAME25's clade-level loss. The array churn (≈20 copies/genome) is
reported as array context, not as per-gene turnover, to avoid conflating E8 with its neighbour 2-ODDs.

## Verdict for the paper
E8 is a fruit-ripening 2-ODD with **no clean 1:1 ortholog** in the S. aethiopicum clade: it is embedded in a
~20-gene chr9 2-ODD expansion, retained as a single near-silent copy only in S. torvum, and **absent in
S. macrocarpon**. It is not selection-testable as an orthoset; the manuscript carries the pre-specified
with/without-E8 Phase-2 comparison. The clean, reportable E8 result is the anchoring failure itself — a
best-hit trap and a lineage-specific array — plus the macrocarpon loss.

## Reproduce
```
# tree already built: results/phase1_anchor/E8_tree.*
# genome-wide E8-tag scan:
for sp in aethiopicum anguivi macrocarpon torvum; do
  awk -F'\t' '$3=="gene" && $9 ~ /Solyc09g089580/' data/genomes/$sp/*_genes.gff3; done
# member tags / expression: scratchpad gff_tags.py / tpm_helper.py
```
