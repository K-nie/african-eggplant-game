# African eggplant comparative-genomics analysis

In-silico comparative and evolutionary genomics across four *Solanum* genomes —
*S. aethiopicum* (cultivated African eggplant), its wild progenitor *S. anguivi*,
*S. macrocarpon*, and the rootstock donor *S. torvum* — with tomato
(*S. lycopersicum*) as the GAME reference and tree root. The work feeds two
manuscripts:

- **Paper 1** — organ-targeted domestication of the GAME steroidal-glycoalkaloid pathway.
- **Paper 2** — *An expanded plant immune-receptor arsenal did not escape the cost of domestication but aims its diversity at the pathogen-recognition surface*

Analysis plans live in `docs/paper1_research_plan.md` and `docs/paper2_research_plan.md`.

## Layout

```
config/        data_sources.tsv (accessions/provenance), eggplant_pub.mplstyle (figure style)
data/          downloaded genome assemblies + annotations (per-genome README with provenance)
orthology/     primary-isoform proteomes + OrthoFinder inputs/outputs
scripts/       local analysis + figure scripts (numbered; see table below)
cluster/       HTCondor .sh/.sub pairs for the heavy steps (see table below)
results/
  figures/     Fig1–Fig9 (pdf/png/tiff) + genetrees/ (per-gene GAME trees)
  tables/      Table1–Table7 + TableS1 (tsv + xlsx)
  source_data/ per-figure source CSV/newick + curated anchor files
  cluster_pull/ artifacts pulled back from the cluster (e.g. nlr/tree/)
```

## Environments

The scripts call tools by name (on `PATH`), so create and activate the project
environment before running anything:

```
conda env create -f envs/phase1.yml   # creates env `eggplant-phase1`
conda activate eggplant-phase1
```

- **Local plotting / analysis** — env `eggplant-phase1` (`envs/phase1.yml`): python 3.10,
  matplotlib, biopython, pandas, openpyxl, mafft, samtools, MCScanX; figure style
  `config/eggplant_pub.mplstyle` (Okabe-Ito, 600 dpi).
- **Local trees / ggtree** — system `Rscript` (treeio, ggtree, ape, ggnewscale).
- **Supplementary-figure renderers** — `scripts/82_rideogram_s13.R` needs R with
  RIdeogram 0.2.2; `scripts/83_jcvi_s9.sh` needs JCVI 1.6.9 (env `jcvi3`, not bundled).
- **Cluster (HTCondor)** — conda envs `phylo_env` (mafft, trimal, iqtree3, raxml-ng)
  and `myconote` (hmmsearch, esl-sfetch). Cluster scripts default `PROJECT_DIR` to
  `$HOME/african-eggplant-game`; set `CLUSTER_HOST` (or an ssh alias) to your submit node.

## Local pipeline (scripts → outputs)

| script | purpose | key output |
|---|---|---|
| `01_fetch_genomes.sh` | fetch the 5-genome assembly + annotation set (accessions in `config/data_sources.tsv`) | `data/genomes/*` |
| `02_build_proteomes.sh` | primary-isoform proteomes (from GFF `primary_isoform=True`, not the `.1` suffix) | `orthology/proteomes/*.fa` |
| `04_genome_summary.py` | assembly + annotation summary from seqkit | Table1, Fig1 |
| `05_orthogroup_summary.py` | OrthoFinder partition + per-species assignment; UpSet | Table2, Table2b, Fig2, Fig2c |
| `06_species_tree.py` | single-copy-ortholog species tree (STAG support) | Fig3 |
| `08_rq0_supermatrix_tree.py` | RQ0 supermatrix/concordance tree over the SCO set | `source_data/Fig3_rq0_supermatrix.nwk` |
| `09_game_inventory.py` | GAME/SGT copy-number matrix + confirmation trees | Table3, Fig4 |
| `10_nlr_repertoire.py` | NLR class counts per species (TNL/RNL/CNL-other) | Table4, Fig5 |
| `11_game_cophylo.py` | per-gene cophylo/tanglegram inputs + tree congruence | Table5 |
| `12_ggtree_game_figures.R` | per-gene GAME ggtree figures, tanglegrams, composite | `figures/genetrees/*` |
| `13_sgt1_array_figure.py` | SGT1 chr06 tandem-array synteny cartoon | Fig6 |
| `14_game4_neighbourhood_figure.py` | GAME4 CYP88B1 neighbourhood map | Fig7 |
| `15_gcf_concordance_figure.py` | RQ0 gene-/site-concordance decomposition | Fig8 |
| `16_nlr_nbarc_tree.R` | NB-ARC backbone fan tree of the whole NLR repertoire (1,460 tips) | Fig9 |
| `17_nlr_expansion_clades.R` | composition of the aeth+ang domestication-lineage expansion clades | Table6 |
| `18_nlr_species_expansions.R` | per-species lineage-specific expansion burden | Table7 |

There is no `03` or `07` — the numbering has gaps; the pipeline is not strictly sequential.

## Cluster jobs (heavy steps, HTCondor)

| job (`cluster/`) | purpose |
|---|---|
| `index_ref`, `download_reseq`, `split_single`, `map_samples`, `merge_filter`, `call_regions`, `variants.dag` | resequencing variant-calling pipeline (reads → *anguivi* assembly). VCF not yet pulled locally |
| `sco_genetrees.dag`, `sco_supermatrix`, `collect_sco_tree` | single-copy-ortholog gene trees + supermatrix/ASTRAL for the RQ0 frame (feeds Fig3, Fig8) |
| `game_fetch_refs`, `game_homology`, `game_family_trees`, `genetree_batch` | GAME per-gene homology + IQ-TREE/RAxML-NG trees (feeds Fig4, Table5, `genetrees/`, Fig6/7) |
| `nlr_scan` | NLR annotation + NB-ARC (PF00931) HMM scan (feeds Table4/Fig5) |
| `nlr_tree` | NB-ARC backbone tree: best domain per NLR → MAFFT → trimAl → IQ-TREE (LG+F+R4, 1000 UFBoot). Pulled to `results/cluster_pull/nlr/tree/` (feeds Fig9, Table6, Table7) |

## Figure and table index

**Shared / RQ0 frame:** Fig1 (genome summary), Fig2 (orthogroups), Fig3 (species tree),
Fig8 (concordance); Table1, Table2, TableS1 (data provenance).
**Paper 1 (GAME):** Fig4 (inventory), Fig6 (SGT1 array), Fig7 (GAME4 neighbourhood),
`genetrees/`; Table3, Table5.
**Paper 2 (NLR):** Fig5 (repertoire), Fig9 (NB-ARC tree); Table4, Table6, Table7.

## Notes

- `source_data/GAME_tomato_anchors.tsv` is curated: each GAME/SGT gene's tomato
  ortholog was read from the aethiopicum best-hit member's GFF `sollyc4.0_ID`
  field, not guessed. GAME11 has no assigned tomato ortholog (recorded as NA).
- The resequencing variant pipeline (`variants.dag` chain) is staged on the cluster;
  no resequencing VCF has been pulled locally, so any within-panel frequency
  analysis is not yet available.
