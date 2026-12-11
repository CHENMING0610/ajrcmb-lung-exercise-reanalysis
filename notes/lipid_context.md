# Lipid background, candidate history and sterol scores

## Candidate history for the supplement

The earlier lung analysis used eight-week training minus control. The DESeq2 lung RNA fit used 20 rats and the fixed 15,893-gene testing family, with 15,886 valid tests. The limma analyses used the 20 RNA-matched rats and all 24 protein-profiled rats on the deposited standardized log₂ reference-ratio scale. Both protein models used a fixed family of 10,344 features. The 20-rat restriction was specified after inspection of the primary RNA and 24-rat protein results. Those 20 rats are a subset of the 24. In the subsequent cross-layer screen, 8,753 genes had an eligible RNA test and one eligible protein feature uniquely attributable to the gene, including 308 in the historical lipid set. *Fads1* and *Cyp4b1* were the two lipid candidates with negative estimates and layer-specific BH q < 0.05 in RNA and the matched-protein fit. The layer-specific q values do not control error across the selection, tissue contrasts, subgroup tests or pathway follow-up.

| Candidate | RNA20 log₂ fold change, q | Matched protein20 standardized log₂ reference-ratio contrast, q | Full protein24 standardized log₂ reference-ratio contrast, q |
|---|---:|---:|---:|
| *Fads1* | −0.222, 0.000958 | −0.159, 0.04314 | −0.150, 0.08088 |
| *Cyp4b1* | −0.131, 0.00540 | −0.328, 0.00176 | −0.315, 0.000512 |

These are the historical screening estimates, with units specific to each molecular layer. The present TMM RNA results use a separate model and scale. The protein input is the [pinned MoTrPAC normalized rat lung-protein matrix](https://raw.githubusercontent.com/MoTrPAC/MotrpacRatTraining6moData/f831a4fe421ec11687640452484a8247137aa74a/data/PROT_LUNG_NORM_DATA.rda), accession [MSV000092911](https://doi.org/10.25345/C5R78603Q). The [historical candidate table](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/blob/acc046411e01d8872880790e50b2e9d22cc69fd0/results/S2_Table1_candidates.tsv) and [replay](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/tree/acc046411e01d8872880790e50b2e9d22cc69fd0) provide the candidate values, code and design. RNA and protein fits start from released count and standardized reference-ratio matrices, respectively. The 20-rat protein sample is nested within the 24-rat sample.

## Background and visualization

Of the 308 historical lipid genes, 254 mapped through unique high-confidence one-to-one Ensembl Compara 116 rat–mouse orthology and 218 met raw CPM ≥1 in at least three libraries in each of six study-by-tissue matrices. Animal-level models for these 218 genes use the candidate specification, including the eight-cell arm-by-sex-by-phase model in REDs. The previously archived additive REDs model is included as a sensitivity check. In the balanced published sample, the two model specifications give identical equally weighted point estimates and different precision. Report the histogram as the distribution of absolute REDs-minus-MoTrPAC differences in heart-minus-liver arm contrasts. The rank is a selection-conditioned description of magnitude, dependent on the 218-gene background and the measured samples. Figure S2 exposes no directions or intervals. These are provided in the full accompanying table and cannot be inferred from absolute magnitudes alone.

*Fads1* ranks 30/218 with a signed change of +0.727 log₂ CPM. *Cyp4b1* ranks 141/218 with a signed change of −0.174 log₂ CPM. On the new saturated scale, *Cyp4b1* lung-only estimates were −0.134 (pointwise 95% CI −0.210 to −0.058) for MoTrPAC and +0.546 (+0.272 to +0.820) for REDs. Its REDs-minus-MoTrPAC lung–heart and lung–liver point estimates were +0.501 and +0.328, respectively. The second selected gene therefore provides a concrete counterexample to generalizing the direction pattern observed for *Fads1*.

| Comparison | Saturated, both intervals exclude zero | Saturated, at least one includes zero | Additive sensitivity, both exclude zero | Additive sensitivity, at least one includes zero |
|---|---:|---:|---:|---:|
| MoTrPAC | 1/10 | 82/208 | 1/10 | 82/208 |
| REDs | 1/4 | 105/214 | 0/3 | 106/215 |
| REDs minus MoTrPAC | 2/7 | 95/211 | 2/8 | 95/210 |

Numerators count genes whose fitted point estimates have opposite signs using heart and liver. Denominators count genes meeting the corresponding interval criterion. The two comparators share the lung term. This comparison is model-dependent and descriptive. It provides no test of prevalence or family-wise error. Pointwise intervals for differences between the two separately estimated arm contrasts rely on an independent-cohort variance sum with a Satterthwaite reference. They do not account for structural differences between the experiments.

## Exploratory sterol scores

Inspecting the benchmark preceded the choice of the cholesterol-biosynthesis score. Fifteen of 104 archived rat members of Reactome R-RNO-191273 and descendants were represented in the 218-gene benchmark. The 15 omit *Fads1* and *Cyp4b1*. *Lss* and *Nsdhl*, the two genes with opposite cross-study comparator signs and both pointwise intervals excluding zero, also enter the score. For each tissue and animal, the first score averages TMM log₂ CPM over the 15 members, and the centered score subtracts the average over the other 203 lipid genes. Apply the same animal-level models to each score, with both REDs specifications archived. The scores describe a post hoc set of transcripts. They do not measure biochemical pathway activity, flux or FADS1 function.

| TMM score and outcome | MoTrPAC pointwise 95% CI | REDs pointwise 95% CI | REDs minus MoTrPAC pointwise 95% CI |
|---|---:|---:|---:|
| Member mean, lung | −0.069 [−0.140, +0.003] | +0.013 [−0.095, +0.120] | +0.081 [−0.043, +0.206] |
| Member mean, heart | +0.087 [+0.041, +0.133] | +0.105 [−0.093, +0.304] | +0.019 [−0.183, +0.221] |
| Member mean, liver | +0.302 [+0.077, +0.527] | −0.369 [−0.731, −0.007] | −0.672 [−1.084, −0.259] |
| Member mean, heart minus liver | −0.215 [−0.444, +0.013] | +0.475 [+0.112, +0.838] | +0.690 [+0.275, +1.105] |
| Centered, lung | −0.051 [−0.120, +0.019] | +0.006 [−0.127, +0.139] | +0.056 [−0.089, +0.202] |
| Centered, heart | +0.087 [+0.035, +0.140] | +0.066 [−0.110, +0.242] | −0.021 [−0.202, +0.160] |
| Centered, liver | +0.309 [+0.076, +0.543] | −0.387 [−0.721, −0.053] | −0.697 [−1.090, −0.303] |
| Centered, heart minus liver | −0.222 [−0.452, +0.008] | +0.453 [+0.102, +0.805] | +0.675 [+0.269, +1.082] |

## Rerun

Run `Rscript --vanilla analysis/replay_lipid_context.R . rebuilt/lipid_context` from the repository root. `benchmark_effects_all.tsv` reports all 218 genes, two REDs specifications, TMM and upper-quartile scales, both within-study estimates and their arithmetic difference. `benchmark_reference_switch_ranks.tsv` reports the 218 signed primary values accompanying the absolute-value histogram. `cholesterol_score_effects.tsv` reports both score definitions and all endpoints. The script checks agreement against the archived additive results and checks the two primary Fads1 estimates and SEs against the main model.
