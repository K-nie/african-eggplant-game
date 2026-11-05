# Genome & annotation summary

**Question.** How do the five assemblies compare on size, contiguity, gene
count, and annotation completeness before any comparative work is built on top
of them?

**Inputs.**
- Assemblies + GFF annotations under `../../data/genomes/*` (fetched by
  `01_fetch_genomes.sh`; accessions/provenance in `../../config/data_sources.tsv`).
- `seqkit` for per-assembly statistics.

**Script.** `../../scripts/04_genome_summary.py`.

**Outputs.**
- `results/tables/Table1_genome_annotation_summary.{tsv,xlsx}` — per-genome
  assembly + annotation metrics.
- `results/tables/TableS1_data_provenance.{tsv,xlsx}` — accession/provenance
  table for every genome used.
- `results/figures/Fig1_genome_annotation_summary.{pdf,png,tiff}` — four panels:
  (a) assembly size and (c) scaffold N50 for all six genomes; (b) gene count and
  (d) BUSCO completeness for the four Mikado-annotated genomes. Panel d reads
  `BUSCO_complete_pct` from `../../results/supplementary/paper1/SupplementaryData_P1S1_genome_parity_busco.tsv`;
  panel c reads `Scaffold_N50_Mb` from Table1. Per-panel source CSVs land in
  `results/source_data/Fig1{a,b,c,d}_*.csv`.

**Figure style (2026-10-10 compliance pass).** Panel letters are lowercase bold
(a/b/c/d); no `set_title`/`suptitle` on the art (the descriptive title lives in
the manuscript caption). Panel d uses a full 0–100 % axis so the ~97 % BUSCO
values are not visually exaggerated by a truncated scale. Regenerate with base
conda python (matplotlib 3.10.9).

**Caveats.**
- The five genomes come from different projects and assembly generations;
  contiguity differences are project artifacts, not biology. Read Table1 as
  context for downstream power, not as a quality ranking.
- Gene counts depend on each project's annotation pipeline. Cross-genome gene
  counts are only loosely comparable; the orthology unit (02) is the fair
  cross-genome comparison.
