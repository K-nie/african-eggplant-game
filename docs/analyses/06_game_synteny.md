# GAME synteny cartoons (Paper 1)

**Question.** Two specific loci in the GAME story need a positional, not just a
count-based, view: the SGT1 tandem array on chr06, and the GAME4 neighbourhood
around its cytochrome P450 partners. Are the copies clustered (tandem duplication) or
dispersed, and is the local gene order conserved across genomes?

**Inputs.**
- Per-genome GFF coordinates for the SGT1 and GAME4 P450-neighbourhood members (from
  `../../data/genomes/*`), keyed by the orthology (02) and inventory (04) units.

**Scripts.**
- `../../scripts/13_sgt1_array_figure.py` — SGT1 chr06 tandem-array synteny
  cartoon → Fig6.
- `../../scripts/14_game4_neighbourhood_figure.py` — GAME4 cytochrome P450
  neighbourhood map → Fig7. GAME4 is the CYP88B1 P450 (Itkin et al. 2013); the
  dispersed neighbours that inflated its raw orthogroup are generic P450s, not
  CYP72. Output file stem retains the legacy `cyp72` token for path stability.

**Outputs.**
- `results/figures/Fig6_SGT1_tandem_array.{pdf,png,tiff}`.
- `results/figures/Fig7_GAME4_cyp72_neighbourhood.{pdf,png,tiff}`.

**Caveats.**
- These are scale-aware cartoons drawn from GFF coordinates, not whole-genome
  synteny alignments. They show local order and spacing for the named members;
  they do not assert collinearity beyond the drawn window.
- Tandem-array interpretation depends on assembly contiguity at that locus. A
  gap or collapsed repeat in one genome can hide or inflate array size — cross-
  check with the Table1 contiguity metrics before over-reading a count.
