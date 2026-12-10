# The wrong GAME4: code and derived tables

Analysis code and derived tables for the study "The wrong GAME4: a silent paralog mimics a domestication target in African eggplant (*Solanum aethiopicum*)".

The study compares four chromosome-scale *Solanum* genomes. These are *S. aethiopicum* (African eggplant), its wild progenitor *S. anguivi*, *S. macrocarpon* and *S. torvum*. Tomato (*S. lycopersicum*) is the reference for the steroidal glycoalkaloid (GAME) pathway genes and roots the trees. The repository also holds scripts and tables for a companion analysis of NLR immune-receptor genes in the same genomes.

The manuscript and the figure files are not part of this repository. The 34 supplementary tables of the article are in `supplementary_tables/Supplementary_Tables_S1-S34.xlsx`, one table per sheet.

## Layout

```
scripts/    analysis and figure scripts, run on a workstation
cluster/    HTCondor job scripts (.sh and .sub pairs, .dag files) for the heavy steps
config/     data sources and accessions, sample groups, plotting style
envs/       conda environment file
results/    derived tables, source data and run logs, one folder per analysis
supplementary_tables/   the supplementary tables of the article as one Excel workbook
```

`results/README.md` lists every results folder with its content and the scripts that write to it. The folders of the analyses added for the article also contain a README with the method, the commands and the output files. Some scripts and READMEs refer to a `docs/` folder. It holds working notes and manuscript files and is not distributed.

The supplementary tables of the article (S1 to S34) are the reference for all reported values. File names under `results/` follow the order in which the analyses were run and do not match the supplementary table numbers.

## Data

No raw data are stored here. `config/data_sources.tsv` lists every assembly, annotation and sequencing run with its accession.

- Genome assemblies, annotations and expression tables of the four species come from the Sol Genomics Network (https://solgenomics.net/ftp/genomes/Solanum_pangenomics/). The RNA-seq runs are in NCBI BioProject PRJNA1073673.
- The *S. aethiopicum* cv Y11 and *S. melongena* cv Gui5 telomere-to-telomere assemblies are NCBI GenBank GCA_054833515.1 and GCA_054833465.1.
- Resequencing and organ RNA-seq reads are in NCBI BioProject PRJNA523664.

`scripts/01_fetch_genomes.sh` downloads the genomes into `data/genomes/`. `scripts/02_build_proteomes.sh` builds the primary-isoform proteomes.

## Software

Create the conda environment before running any script. The scripts call tools by name, so the tools must be on `PATH`.

```
conda env create -f envs/phase1.yml
conda activate eggplant-phase1
```

Additional requirements:

- R with ggtree, treeio, ape and ggnewscale for the tree figures.
- R with RIdeogram 0.2.2 for the chromosome maps (`scripts/fig1_rideogram.R`, `scripts/82_rideogram_s13.R`).
- JCVI in a separate environment for the synteny panels (`scripts/fig1_assemble.py`, `scripts/83_jcvi_s9.sh`).
- HyPhy 2.5.101 for the codon tests and the power simulations. The simulator `SimulateMG94.bf` (hyphy-analyses, commit 21d0d5b) is vendored under `scripts/vendor/`.
- DIAMOND, MCScanX 1.0.0 and OrthoFinder for homology, synteny and orthogroups.

## Running

Run every script from the repository root. Paths inside the scripts are relative to the root. Scripts that need a working directory for intermediate files write to `scratch/` under the root.

The numbered scripts in `scripts/` follow the order in which the analyses were developed. The numbering has gaps, and the scripts are not one linear pipeline. Each script states its inputs and outputs in its header.

The cluster scripts were written for an HTCondor pool. Paths in the `.sub` files start at the home directory of the submitting account (`$ENV(HOME)`). Adjust them to your own project directory before submitting.

## Main-text figures

`python scripts/g3_figures.py` rebuilds the figure set into `figures_G3/` as PDF and 600 dpi TIFF. A subset can be named, for example `python scripts/g3_figures.py fig6 fig8`.

| Figure | Content | Script |
|---|---|---|
| 1 | Chromosome maps of the pathway loci and synteny with tomato | `fig1_rideogram.R`, `fig1_assemble.py` |
| 2 | Species tree | `06_species_tree.py` |
| 3 | Pathway chemistry | `45_sga_chemistry_figure.py` |
| 4 | Copy-number inventory | `09_game_inventory.py` |
| 5 | SGT1 locus | `13_sgt1_array_figure.py` |
| 6 | Identifying GAME4 | `66_fig8_resolving_game4.py` |
| 7 | Codon-selection tests | `26_game_selection_figure.py` |
| 8 | Gilo and Shum contrast | `g3_figures.py` (`fig8`) |
| 9 | Genome-wide audit of annotation labels | `phase1b_pangenome/pg_fig9_label_audit.py` |

## Analyses added for the article

| Analysis | Scripts | Results |
|---|---|---|
| Genome-wide audit of best-hit and syntenic copies | `scripts/phase1b_pangenome/`, `cluster/offload_20261207/` | `results/phase1b_pangenome/` |
| Power of the codon tests and minimum detectable FST | `scripts/power_*.py`, `cluster/offload_20261207/power.*` | `results/power_analysis/` |
| Polarized GAME4 differences and RNA-seq check of the gene model | `scripts/game4_polarize.py`, `scripts/game4_mac_rnaseq_check.py` | `results/game4_polarize/` |
| Read mappability at the two GAME4 copies | `scripts/mappability_game4_simulate.py` | `results/mappability_game4/` |
| GAME9 locus | `scripts/game9_*.py` | `results/game9_locus/` |
| Branch substitution counts | `scripts/table6_branch_substitutions.py` | `results/table6_branch_subs/` |
| GAME4 paralog residues | `scripts/game4_paralog_residues_*.py` | `results/game4_paralogs/` |
| SNP counts at each filtering step | `cluster/snp_counts_20261208/` | `results/tables/Table_snp_counts.tsv` |

## Citation

Cite the article and this archive. The archive DOI for all versions is 10.5281/zenodo.22758552. `CITATION.cff` holds the machine-readable record.

## License

MIT. See `LICENSE`. The vendored HyPhy analysis script keeps its own license.
