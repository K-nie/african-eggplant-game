# Phylogenetic correction of GAME/SGT copy-number departures (Paper 1)

## What this does and why

The GAME/SGT copy-number inventory (`results/cluster_pull/game/out/game_inventory.tsv`)
counts steroidal-glycoalkaloid biosynthesis gene copies in four *Solanum* genomes.
Read naively, each genome is an independent data point — but it is not. *S. aethiopicum*
and *S. anguivi* are sister taxa (anguivi is the wild progenitor of aethiopicum), so a
copy-number state the two share can be a **single ancestral event counted twice**
(phylogenetic pseudoreplication). Comparing "domesticated vs wild" copy numbers without
accounting for the tree inflates any signal the two sisters share.

This analysis maps copy number onto the species tree by **maximum parsimony** and reports
the branch on which each duplication/gain/loss arose. That polarises every departure to
its point of origin and shows which "domesticated" signals are in fact shared ancestral
states that predate domestication.

## Method

- **Model:** ordered Sankoff parsimony with cost matrix `cost(i, j) = |i − j|`, i.e. each
  gained or lost gene copy counts as one event. States are integer copy numbers 0–5.
- **Tree:** the four-taxon species tree `results/source_data/Fig3_species_tree.nwk`,
  `(torvum,(macrocarpon,(anguivi,aethiopicum)N2)N1)N0`. *S. torvum* is the outgroup, which
  roots the tree and polarises gain vs loss. Branch lengths are not used by parsimony;
  only the topology.
- **Trait table:** the copy-number columns of `game_inventory.tsv`.
- **GAME4 correction:** the GAME4 orthogroup count (5:4:5:1) is inflated by neighbouring
  cytochrome-P450 genes co-clustered in the same orthogroup; the true steroidal ortholog is
  single-copy in every genome (per the inventory `interpretation` column and the Fig-7 CYP
  neighbourhood analysis). GAME4 is therefore forced to 1:1:1:1 before reconstruction, so the
  event map reflects biology rather than an annotation artefact.
- **Ambiguity:** where the root state is unresolved (equally parsimonious reconstructions),
  the branch assignment is flagged `ambiguous = TRUE` in `branch_events.tsv` and marked with
  an asterisk in the figure.

## Reproduce

```bash
cd /Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis
/usr/local/bin/Rscript scripts/46_game_phylocorrect.R
/Users/black_einstein/miniconda3/envs/eggplant-phase1/bin/python scripts/47_game_phylocorrect_figure.py
```

## Inputs

- `results/source_data/Fig3_species_tree.nwk` — 4-taxon species tree (torvum outgroup).
- `results/cluster_pull/game/out/game_inventory.tsv` — GAME/SGT copy-number trait table.

## Outputs

- `results/game_phylocorrect/ancestral_states.tsv` — tip + internal-node (N0/N1/N2) MPR
  copy-number states per gene; ambiguous states written as an interval (e.g. `1-2`).
- `results/game_phylocorrect/branch_events.tsv` — per-branch copy-number changes
  (gene, branch, parent_state, child_state, delta, event, ambiguous).
- `results/figures/Fig_P1_game_copynumber_phylo.{pdf,png,tiff}` — Figure 17:
  (A) species tree with per-branch events, anguivi+aethiopicum ancestral branch highlighted;
  (B) tip × gene copy-number heatmap for departure families.

## Result

Five families depart from single-copy. Parsimony assigns each to a branch:

| Gene | Branch | Δ | Event | Note |
|------|--------|---|-------|------|
| SGT1 | N1→N2 (anguivi+aethiopicum ancestor) | +4 | gain | tandem expansion, **predates domestication** |
| GAME17 | N1→N2 (anguivi+aethiopicum ancestor) | +1 | gain | **predates domestication** |
| GAME6 | macrocarpon terminal | +1 | gain | independent-domestication lineage |
| GAME2 | torvum terminal | +1 | gain | outgroup-specific; root state ambiguous* |
| GAME18 | N0→N1 | +1 | gain | ambiguous* (gain on N1 vs loss on torvum) |

**Key correction.** The most striking departure — SGT1 at five copies in *S. aethiopicum* —
is not a domestication signal. It maps to a single expansion on the ancestral branch shared
with the wild progenitor *S. anguivi* (which also carries five copies), so it arose before
aethiopicum was domesticated. GAME17's gain sits on the same branch. Counting aethiopicum and
anguivi as two independent five-copy observations would double-count one ancestral event. The
only lineage-specific expansion in a domesticate is GAME6 in *S. macrocarpon*, an independent
domestication.

## Caveats

- **n = 4 taxa.** With four genomes the tree is shallow (one non-trivial split within the
  ingroup, N1→N2); formal phylogenetic-comparative tests (phylogenetic ANOVA, PGLS) are
  underpowered and are not attempted. This analysis is descriptive event-mapping, not a
  hypothesis test.
- Parsimony assumes the minimum number of changes; with deeper taxon sampling a
  likelihood/Dollo model would be preferable, but for integer copy numbers over a single
  informative branch the parsimony map is unambiguous except where flagged.
- Two events (GAME2, GAME18) have unresolved root states and are flagged; their direction
  (gain vs loss) depends on the outgroup rooting.

## Tool versions

- R 4.x with `ape` 5.8.1 (Sankoff reconstruction hand-coded on the fixed rooted tree).
- Python (`eggplant-phase1` conda env): matplotlib, pandas, numpy.
- `scripts/46_game_phylocorrect.R`, `scripts/47_game_phylocorrect_figure.py`.
