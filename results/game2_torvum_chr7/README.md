# GAME2 codon tests with the syntenic *S. torvum* copy (2026-12-23)

## Question

The per-family GAME2 codon tests (Supplemental Tables S6 and S16) and the *S. torvum*-matched per-branch dN/dS fit
(Figure 8c, Table S15) had used the *S. torvum* chromosome-10 gene Soltor1_10g021360. The ortholog audit
(`results/pathway_ortholog_audit`) shows that this gene is not at the syntenic position. The positional ortholog is
Soltor1_07g014590 on chromosome 7. This run repeats the tests with Soltor1_07g014590 and asks whether any GAME2 result
changes.

## Inputs

- CDS and proteins of Solaet3_07g025770, Solang8_07g023880, Solmac3_07g016090 (unchanged) and Soltor1_07g014590, taken
  from `data/genomes/<sp>/` (longest isoform).
- The chr10 alignment `GAME2_chr10.codon.fasta` is the committed input and is kept for comparison.
- Species tree `species.nwk`, RELAX labelling `species.relax.nwk` (*S. macrocarpon* = test), torvum-matched tree
  `species_tm.nwk`.

## Commands (from `analysis/`)

```bash
bash scripts/game17_18_removal/23_game2_torvum_chr7.sh             # CDS/protein, MAFFT, pal2nal, HyPhy on chr7 and chr10
python3 scripts/game17_18_removal/24_torvum_matched_game2chr7.py    # torvum-matched supermatrix with the chr7 block
python3 scripts/game17_18_removal/25_supermatrix_game2chr7.py       # GAMEonly / GAMEnoGAME4 matrices (2,918 / 2,436 codons)
bash scripts/game17_18_removal/26_supermatrix_fits_game2chr7.sh     # supermatrix BUSTED / RELAX / FitMG94
python3 scripts/game17_18_removal/28_install_game2chr7.py           # install into S6/S16, BH q, by-class HMP
python3 scripts/game17_18_removal/29_perbranch_dnds_table.py        # regenerate Table_P1_perbranch_dnds.tsv (S15)
python3 scripts/game17_18_removal/20_supermatrix_summary.py         # supermatrix_old_new.tsv
```

Settings are the same as the committed runs:
- HyPhy 2.5.101 with `TOLERATE_NUMERICAL_ERRORS=1`.
- BUSTED `--srv Yes`, one single run plus five multi-start runs (`--starting-points 10`, seeds 11, 23, 37, 49, 101). The
  run with the best alternative log-likelihood is reported.
- RELAX `--test Test` and aBSREL at defaults.
- FitMG94 `--type local --lrt Yes --frequencies CF3x4`.
- Alignment: MAFFT 7.526 L-INS-i on proteins, back-translated with pal2nal.

## Alignment

- The chr7 alignment has 502 codon columns, the same as the chr10 one.
- The Soltor1_07g014590 model is truncated. It covers *S. aethiopicum* codons 303–502 (200 codons). *S. torvum* is
  gapped in columns 1–302.
- All 502 columns are kept, and the three ingroup sequences are complete.
- 14 codon columns vary within the ingroup. In 6 of them *S. torvum* has no state, so the truncation removes outgroup
  information at 6 of the 14 informative columns. It removes no ingroup information.

## Results (old = chr10 *S. torvum*, new = chr7 *S. torvum*)

| test | old | new |
|---|---|---|
| BUSTED p (best of 5 starts) | 0.500 | 0.500 |
| RELAX p (K) | 0.262 (K = 0) in the rerun; committed S6 value 0.846 | 0.328 (K = 0) |
| RELAX BH q (nine families) | 0.95 | 0.74 |
| aBSREL branches with corrected P ≤ 0.05 | 0 of 5 | 0 of 5 |
| GAMEonly supermatrix BUSTED p (best of 5) | 0.0966 | 0.0938 |
| GAMEonly supermatrix RELAX p (K) | 0.603 (0.682) | 0.205 (0.718) |
| torvum-matched dN/dS, *S. torvum* | 0.2950 (0.2431–0.3533) | 0.2976 (0.2395–0.3655) |
| torvum-matched dN/dS, *S. macrocarpon* | 0.4306 (0.2608–0.6538) | 0.4278 (0.2571–0.6527) |
| torvum-matched dN/dS, Node1 | 0.5184 (0.3308–0.7585) | 0.4898 (0.3097–0.7215) |
| BH-corrected and harmonic-mean results | no test significant | no test significant |

Figure 8c values are unchanged at two decimals, apart from the upper CI of *S. torvum* (0.35 → 0.37). The full supermatrix
comparison is in `results/game17_18_removal/supermatrix/supermatrix_old_new.tsv`.

## Caveats

- RELAX on GAME2 alone is unstable at K = 0. The same chr10 input gave p = 0.846 in the committed run and 0.262 when
  rerun. No GAME2 RELAX value is significant in any run.
- The power simulation for GAME2 (S29) was fitted on the chr10 alignment and was not repeated.

## Outputs

`GAME2_chr7.{cds.fna,pep.faa,pep.aln.faa,codon.fasta}`, the HyPhy JSONs and logs for chr7 and chr10 (`*.BUSTED*.json`,
`*.RELAX.json`, `*.aBSREL.json`), `torvum_matched_GAME2chr7_supermatrix.fasta` and its FitMG94 JSON, and `run.log`.
