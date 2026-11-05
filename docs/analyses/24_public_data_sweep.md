# Exhaustive public-data sweep for the "lever" datasets (Paper 1)

**Status: complete (2026-10-13). Author: Benjamin Narh-Madey.**

## Question / why

The reviewer-endorsed way to move Paper 1 from "well-supported candidate" to "demonstrated
mechanism" is not more compute but one of two small datasets: (i) a **matched Gilo-vs-Shum
(fruit-crop vs leaf-crop) transcriptome** to test the regulatory/organ-partition claim directly,
or (ii) a **per-accession fruit-vs-leaf steroidal-glycoalkaloid (SGA) metabolite panel** to anchor
the phenotype. This sweep asks, exhaustively and programmatically, whether either already exists in
any public archive before any wet-lab or new-sequencing route is considered. It also hardens the
manuscript's data-availability limitation with an auditable, dated search of record.

## Sources, queries, access date

All queries run 2026-10-13 against public REST endpoints (no authentication). NCBI taxon ID for
*Solanum aethiopicum* = **205524** (verified via NCBI taxonomy; note 4071 is *Capsicum*, not this
species).

- **ENA Portal API** (`https://www.ebi.ac.uk/ena/portal/api/search`): `result=read_run`,
  `query=tax_tree(205524)`, fields run/study/library_strategy/scientific_name/tissue_type/cultivar/
  sample_description, `limit=0` (all). → 429 runs across 9 studies (saved `ena_aeth_runs.tsv`).
- **NCBI SRA / GEO / BioProject** (E-utilities `esearch`): `txid205524[Organism]` and plain-text
  `Solanum aethiopicum`. GEO (`db=gds`) = **0 series**.
- **EBI BioStudies / ArrayExpress** (`/biostudies/api/v1/search`): `Solanum aethiopicum RNA`.
- **MetaboLights** (EBI search + study WS) and **Metabolomics Workbench** (`/rest/study`): organism
  = *Solanum aethiopicum*.

## Result — transcriptome (the organ-partition lever)

Every *S. aethiopicum* RNA-seq run in the public record, by study × tissue × cultivar:

| Study | n runs | tissue | accession / group |
|---|---:|---|---|
| PRJNA1073673 (Benoit 2025) | 21 | leaf | PI 424860 (**Gilo**) |
| PRJNA523664 (tissue atlas, **already used**) | 10 | leaf 5 / fruit 2 / flower 2 / root 1 | single **Gilo** genotype |
| PRJNA427876 (Gramazio et al., marker discovery) | 1 | leaf | AET_SG (one accession; also S. melongena / integrifolium / sisymbriifolium in the study) |
| PRJNA294406 (draft-genome transcriptome) | 1 | pooled young leaf+floral bud+young fruit | BBS135 (**Gilo**) |
| PRJNA1173246 (Y11 T2T genome project) | 1 | pooled FL-cDNA (Iso-Seq, annotation) | Y11 |

**No Shum (leaf-crop), Kumba, or Aculeatum RNA-seq exists** (grep for shum/kumba/aculeatum = 0).
**No Gilo-vs-Shum contrast and no within-accession fruit-vs-leaf comparison exists beyond the
single-Gilo atlas (PRJNA523664) the paper already uses.** All *S. aethiopicum* expression is Gilo
(PI 424860 all-leaf, BBS135 pooled, the atlas), the Y11 pooled annotation Iso-Seq, or one
marker-discovery accession (AET_SG, n=1 leaf). GEO holds no series. **The matched transcriptome
lever does not exist publicly.**

## Result — metabolite (the SGA-phenotype anchor)

One new find, **MetaboLights MTBLS14440** (public 2026-05-06, CC0): *"Untargeted metabolomics
dataset of fruits from three core Solanum germplasms"* — *S. melongena* (J01–J06), *S. undatum*
(Y01–Y06), and ***S. aethiopicum* (G01–G06)**, 6 fruit replicates each, LC-MS, untargeted.

- This is the **first public *S. aethiopicum* metabolomics dataset**. But it is **fruit-only,
  one germplasm (6 reps), species-level** (vs *melongena*/*undatum*) — there is **no leaf, no
  Gilo/Shum split**, so it **cannot test the organ partition**. It is untargeted, not SGA-targeted.
- Usable, modestly: it could establish whether steroidal glycoalkaloid features are detectable in
  *S. aethiopicum* fruit and how they compare to *melongena*, supporting the "the SGA phenotype is
  real" framing — **not** the organ-contrast lever.
- Metabolomics Workbench: no *aethiopicum* studies.

## Conclusion

Neither lever exists in public data. The exhaustive, multi-archive search (date above) confirms and
now documents the manuscript's limitation: there is no matched Gilo-vs-Shum organ transcriptome and
no per-accession fruit-vs-leaf SGA panel to be mined. One partial resource (MTBLS14440 fruit
metabolomics) was found and is worth downloading to check the SGA profile, but it does not upgrade
the claim. Converting "candidate" to "demonstrated" therefore requires newly generated data (a
matched Gilo/Shum organ transcriptome and/or a targeted fruit-vs-leaf SGA panel), as pre-registered
in README 23 §6.

## Corrections surfaced

- **README 20 fixed:** it described PRJNA1073673 as "seedling/flower/apex tissues"; the deposited
  ENA metadata for all 21 runs is **leaf, PI 424860 (a single Gilo accession)**. Corrected there.
  The core point (single Gilo genotype, no Shum) is unchanged.

## Reproduce

```bash
TAX=205524
curl -s "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=tax_tree(${TAX})&fields=run_accession,study_accession,library_strategy,library_source,scientific_name,sample_title,tissue_type,cultivar,sample_description,read_count&format=tsv&limit=0"
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=Solanum+aethiopicum"
curl -s "https://www.ebi.ac.uk/ebisearch/ws/rest/metabolights?query=Solanum%20aethiopicum&format=json&size=10"
curl -s "https://www.metabolomicsworkbench.org/rest/study/study_title/aethiopicum/summary"
curl -s "http://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS14440/s_MTBLS14440.txt"
```

## Tool versions

curl (system); public REST endpoints ENA Portal API, NCBI E-utilities, EBI Search/BioStudies,
MetaboLights WS, Metabolomics Workbench REST. Access date 2026-10-13. Raw ENA pull retained at
`scratchpad/ena_aeth_runs.tsv` for audit.
