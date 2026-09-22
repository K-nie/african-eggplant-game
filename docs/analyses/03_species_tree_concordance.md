# Species tree & concordance (RQ0 frame)

**Question.** What is the species relationship among the four *Solanum* genomes
(tomato as root), and how much of the genome actually agrees with that tree?
Everything downstream — GAME cophylo, NLR expansion clades — is read against
this frame, so it needs both a tree and an honest measure of its support.

**Inputs.**
- Single-copy-ortholog (SCO) set from the orthology unit (02).
- SCO gene trees + supermatrix built on the cluster (`sco_genetrees.dag`,
  `sco_supermatrix`, `collect_sco_tree`; ASTRAL for the coalescent tree).

**Scripts.**
- `../../scripts/06_species_tree.py` — SCO species tree with STAG support → Fig3.
- `../../scripts/08_rq0_supermatrix_tree.py` — supermatrix/concordance tree over
  the SCO set → `results/source_data/Fig3_rq0_supermatrix.nwk`.
- `../../scripts/15_gcf_concordance_figure.py` — gene- and site-concordance
  factor (gCF/sCF) decomposition of the RQ0 tree → Fig8.

**Outputs.**
- `results/figures/Fig3_species_tree.{pdf,png,tiff}`.
- `results/figures/Fig8_gcf_concordance.{pdf,png,tiff}`.
- `results/source_data/Fig3_rq0_supermatrix.nwk` and the gCF/sCF source tables
  under `results/source_data/`.

**Caveats.**
- Bootstrap/STAG support can be high while concordance is low; that is exactly
  why Fig8 exists. Cite gCF/sCF alongside branch support, never support alone.
- Only five taxa, so the topology is shallow; the value is in the concordance
  decomposition (how much of the genome tells a different story), not in a
  contested topology.
- **The contested-node quartet asymmetry is reported descriptively, not tested as a
  polytomy (limitation, not run).** At the contested internal branch the two minority
  quartet-frequency alternatives are unequal (the ~7.8% vs ~2.2% split), which under a
  strict ILS-only expectation should be roughly symmetric; an asymmetry can indicate
  gene flow / introgression rather than pure incomplete lineage sorting. A formal
  ASTRAL polytomy-null test at that node (does the branch differ from a hard polytomy?)
  would put a p-value on whether the node is resolvable, and a symmetry test would
  separate ILS from introgression. Neither was run. The node is therefore presented as
  a low-concordance branch with an asymmetric minority signal, **not** as a resolved
  bifurcation nor a tested polytomy — cite the gCF/sCF decomposition and the asymmetry,
  and avoid asserting the node is confidently resolved.
