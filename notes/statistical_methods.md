# Statistical checks for the Research Letter

The replay uses public count inputs, a fixed source manifest and a 218-gene lipid benchmark. The following components can be run from the repository root after installation of the dependencies. The background precision command reproduces the archived additive-model comparison.

```sh
Rscript --vanilla analysis/run_submission_stats.R . rebuilt/submission_stats
python3 analysis/audit_reds_selection.py . rebuilt/submission_stats
Rscript --vanilla analysis/audit_background_precision.R . rebuilt/submission_stats
```

Packages and versions used by the count-level scripts are recorded in the output session info. The studies are kept in their native exposure contrasts. The contrasts are treadmill minus sedentary handling in MoTrPAC and higher minus lower work requirement under wheel running in REDs.

## Sex, collection phase and normalization

The same 20 MoTrPAC and 24 REDs animals are reconstructed from the released counts and metadata. The MoTrPAC four-cell model is sex by exposure. The REDs eight-cell model crosses sex, exposure, and ZT; each sex estimate gives its ZT05 and ZT17 exposure contrasts equal weight. The pointwise intervals use HC3 and a Student-t reference with 16 residual degrees of freedom in each fit. All are exploratory, with candidate and contrasts explored in these cohorts. Male-minus-female refers to the difference in the two exposure contrasts. In REDs the phase interaction and sex-by-phase interaction concern differences in those exposure contrasts.

The rat results include equal-sex summaries. The heart-minus-liver contrast is near zero when averaged across the two opposite-signed sex-specific point estimates. Between-study comparisons subtract estimates for the same sex, with a separate equal-sex summary on the same normalized scale. The subtraction is descriptive.

For the CLR sensitivity, a separate reference gene set is fixed within each cohort before fitting. Genes must occur uniquely across its three organs and have raw CPM of at least 1 in at least three libraries in each organ. In each animal-organ library, subtract the average log2(count + 0.5) of this common reference set from the same transformed Fads1 count. The 11,483 rat and 11,598 mouse reference genes include Fads1 and are listed with stable IDs. This changes the relative denominator without resolving tissue-dependent molecular handling, cell mixture, or absolute RNA abundance. The upper-quartile sensitivity retains the original definitions.

`sex_and_phase_models.tsv` includes estimates, HC3 SEs, intervals, and nominal model t and P values for numerical audit. `same_sex_descriptive_discrepancies.tsv` gives cross-cohort differences as point estimates and retains the within-study intervals in separate columns. Equal-sex TMM point estimates are checked against the original analysis within 1e−10, and intervals against the corresponding original model specification. `fit_diagnostics.tsv` gives per-animal leverage and heart-minus-liver residuals. `clr_reference_genes.tsv` lists the denominator sets.

A direct repeat using the treatment-by-sex model and `sandwich::vcovHC` reproduced the rat heart-minus-liver interaction estimate +0.5219198. HC0 gives SE 0.1934622 and nominal P = 0.01584366. The specified HC3 gives SE 0.2418278 and nominal P = 0.04645007.

The released public metadata do not establish permutation exchangeability for the selected endpoint animals. In particular, permutation of exposure within sex tests a sharp null of no exposure effect; it does not by itself test a sex interaction in the presence of an exposure effect. No equivalence contrast or equivalence bounds were specified, and the exposures differ between studies.

## Batch, date and source availability

The MoTrPAC diagnostic sample map, batch-by-tissue-by-sex-by-arm table, calendar support table and date-model leverage tables are generated from the original mapping. A constant additive scale offset that is unique to each tissue cancels in group contrasts. A tissue-specific processing effect that varies by group remains unidentified. Date is nested within sex and there is partial within-sex within-date arm overlap. The full n=20 design contains unit-leverage rows and cannot be used for the same HC3 calculation. The restricted n=11 comparison uses four overlapping blocks and five residual degrees of freedom.

The two REDs selection tables reconcile every one of the 419 GEO listed libraries to its released count header. The source article's sample collection paragraph gives 80 animals, 10 per sex-by-workload-by-ZT cell at sacrifice. The actual 24 selected IDs are the entire publicly sequenced lung, heart, or liver cohort in all cases. There are also 12 male identifiers with other organs only. The available metadata do not establish an animal crosswalk linking excluded mice to individual phenotypes or show the original selection probabilities. The audit does not impute unobserved covariates or rank neglected variables. The presence of three sequenced animals in every target cell does not rule out selection bias.

Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC11378950/
Series: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243060

## Background precision

The TMM benchmark refit uses the original gene mapping, viability threshold, and specified animal models. It checks both reference-specific cross-cohort estimates and intervals against the release, then generates pointwise within-cohort intervals. The resulting gene table records how many of the two intervals exclude zero, plus whether their point estimates have different signs. Summaries for the two cohorts and their descriptive discrepancy are kept separate. This is a precision-stratified description, with selection and multiplicity left explicit, not null calibration or a rate of confirmed biological reversals.
