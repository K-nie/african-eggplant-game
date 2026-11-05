# Public fruit metabolomics confirms the SGA phenotype in *S. aethiopicum* (MTBLS14440)

**Status: complete (2026-10-13). Author: Benjamin Narh-Madey.**

## Question / why

Paper 1 argues that the GAME steroidal-glycoalkaloid (SGA) pathway is productive in African
eggplant but carries no *measured* phenotype for the sequenced material (a stated limitation). The
public-data sweep (README 24) found one usable metabolite resource: MetaboLights **MTBLS14440**,
an untargeted LC-MS dataset of **fruit** from three *Solanum* germplasms (*S. aethiopicum* G01-G06,
*S. melongena* J01-J06, *S. undatum* Y01-Y06; 6 biological replicates each, uniform field
conditions). This analysis asks the one question that dataset can answer: **are the GAME-pathway
SGAs (solasonine, solamargine, the aglycone solasodine) present in *S. aethiopicum* fruit, and how
do they compare to the two relatives?**

## Data

- MTBLS14440 ISA-Tab + two metabolite assignment files (MAFs), downloaded 2026-10-13 to
  `data/metabolomics/MTBLS14440/`:
  `m_MTBLS14440_LC-MS_positive_reverse-phase_v2_maf.tsv` (6,625 features) and the negative-mode MAF
  (5,347 features). Each MAF carries per-sample abundances for the 18 fruit samples.
- **The MAF is untargeted and unannotated:** `metabolite_identification` holds XCMS-style feature
  labels (`M<m/z>T<RT>`), and `chemical_formula`/`database` are empty. There are no compound names.
  Matching is therefore by **accurate-mass adduct m/z** only.

## Method

- `scripts/58_mtbls14440_sga_mining.py`: for each diagnostic SGA adduct, find the nearest feature
  within 0.01 Da (~11 ppm at m/z 884) and compare the three germplasms. Monoisotopic targets:
  solasonine C45H73NO16 ([M+H]+ 884.5002, [M-H]- 882.4857); solamargine C45H73NO15 ([M+H]+ 868.5053,
  [M-H]- 866.4908, [M+HCOO]- 912.4963); solasodine C27H43NO2 ([M+H]+ 414.3366); α-tomatine
  C50H83NO21 ([M+H]+ 1034.553) as a tomato-specific negative control.
- Group means over 6 replicates; fold change *aethiopicum*/*melongena*; two-sided Mann-Whitney U
  (6 vs 6; exact two-sided minimum p = 0.002165 under complete rank separation).

## Result

*S. aethiopicum* fruit is strongly and significantly enriched in the GAME-pathway SGAs, confirmed by
independent adducts and the co-eluting aglycone (`results/metabolomics/MTBLS14440_sga_features.tsv`):

| compound | adduct | mode | ppm | aeth mean | mel mean | fold (aeth/mel) | MWU p |
|---|---|---|---:|---:|---:|---:|---:|
| **solasonine** | [M+H]+ | pos | −0.0 | 1.45×10⁹ | 1.49×10⁸ | **9.7** | 0.0022 |
| **solamargine** | [M+H]+ | pos | −0.2 | 3.49×10⁶ | 3.25×10⁵ | 10.8 | 0.0022 |
| **solamargine** | [M−H]− | neg | −1.8 | 3.26×10⁷ | 1.38×10⁶ | **23.7** | 0.0022 |
| **solamargine** | [M+HCOO]− | neg | +0.4 | 1.90×10⁶ | 1.50×10⁵ | 12.7 | 0.0022 |
| solasodine (aglycone) | [M+H]+ | pos | −1.3 | 4.22×10⁶ | 3.27×10⁵ | 12.9 | 0.0022 |
| α-tomatine (control) | [M+H]+ | pos | +3.2 | 5.70×10⁶ | 2.20×10⁶ | 2.6 | 0.065 |

- **Solasonine and solamargine**, the two main eggplant SGAs and direct GAME-pathway products, are
  present in all 6 *S. aethiopicum* fruit replicates and run **~10-24× higher than in cultivated
  *S. melongena*** (and above *S. undatum*), with **complete rank separation** (every aeth replicate
  exceeds every melongena replicate; MWU p = 0.0022, the 6-vs-6 floor). Solasonine's [M+H]+ matches
  to < 1 ppm.
- The **solasodine** aglycone co-elutes with solasonine (RT ≈ 412 s), consistent with an in-source
  fragment, corroborating the identity.
- The **α-tomatine** mass is present but low and **not** *aethiopicum*-enriched (fold 2.6, p = 0.065)
  — the correct negative behaviour for a non-tomato sample, a built-in specificity check.

## Interpretation (and hard scope limits — read before citing)

- **What it shows:** the GAME pathway is productive in the eaten organ (fruit) of *S. aethiopicum*,
  which accumulates more solasonine/solamargine than domesticated *S. melongena* fruit. This is a
  measured-metabolite anchor for the otherwise sequence-only phenotype claim, consistent with African
  eggplant fruit retaining bitter-defence chemistry rather than having it tuned away.
- **What it does NOT show (does not upgrade the paper's central claim):**
  1. **Fruit only, one germplasm, species-level.** There is no leaf sample and no Gilo-vs-Shum split,
     so this cannot test the organ-partition (fruit-crop vs leaf-crop) hypothesis — the paper's
     regulatory claim. The *S. aethiopicum* germplasm is a single fruit-crop accession (unknown
     Gilo/Shum), not the sequenced panel.
  2. **Annotation is by accurate mass + adduct pattern + aglycone co-elution (MSI level 2-3), not
     authentic standards (level 1).** The identities are well-supported but not standard-confirmed in
     this reanalysis.
  3. **Untargeted relative intensities**, not absolute quantification; fold changes are
     semi-quantitative.
- It is independent of the sequenced accessions, so it is corroborating *context* for the SGA
  phenotype, not evidence for the specific cis-variants or the organ contrast.

## Reproduce

```bash
# data already in data/metabolomics/MTBLS14440/ (download cmds in README 24)
conda activate eggplant-phase1   # python + scipy
python scripts/58_mtbls14440_sga_mining.py
```

## Outputs

- `results/metabolomics/MTBLS14440_sga_features.tsv` — matched SGA features, per-germplasm means,
  fold, Mann-Whitney p.
- `data/metabolomics/MTBLS14440/` — the downloaded ISA-Tab + MAFs.

## Tool versions

Python 3 (env `eggplant-phase1`) with scipy (`mannwhitneyu`). Source: MetaboLights MTBLS14440
(public 2026-05-06, CC0), accessed 2026-10-13.
