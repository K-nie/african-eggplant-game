# Orthology

**Question.** How do genes partition into orthogroups across the genomes — what
is shared by all, what is lineage-restricted, and how many copies does each
species carry per group? This is the backbone every downstream comparison
(GAME copy number, NLR counts, the species tree) rests on.

**Inputs.**
- Primary-isoform proteomes in `../../orthology/proteomes/*.fa`, built by
  `02_build_proteomes.sh`. Primary isoform is taken from the GFF
  `primary_isoform=True` attribute — **not** the `.1` transcript-suffix
  heuristic, which picks the wrong isoform for many models.
- OrthoFinder inputs/outputs under `../../orthology/`.

**Scripts.**
- `../../scripts/02_build_proteomes.sh` — proteome construction.
- `../../scripts/05_orthogroup_summary.py` — OrthoFinder partition, per-species
  assignment counts, UpSet intersection.

**Outputs.**
- `results/tables/Table2_orthogroup_statistics.{tsv,xlsx}` — orthogroup-level
  partition summary.
- `results/tables/Table2b_orthogroup_per_species.tsv` — per-species assignment
  counts.
- `results/figures/Fig2_orthogroup_summary.{pdf,png,tiff}`.
- `results/figures/Fig2c_orthogroup_upset.{pdf,png,tiff}` — intersection UpSet.

**Caveats.**
- Orthogroup membership is only as good as the proteome inputs; a missed primary
  isoform propagates into every copy-number claim downstream. The
  `primary_isoform=True` rule is the guard against that — keep it.
- Species-specific orthogroups partly reflect annotation depth, not only biology.
  Weigh singleton/lineage-restricted counts against the Table1 gene counts.
