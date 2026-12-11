# Statistical checks for the revised three-organ Research Letter

Run `sh replay.sh` from the repository root to regenerate the models and the diagnostics described below. The replay starts with the frozen public gene-level counts and metadata.

```sh
shasum -a 256 -c SHA256SUMS.txt
Rscript --vanilla analysis/fit_public_counts.R inputs rebuilt
Rscript --vanilla analysis/verify_public_counts.R rebuilt
Rscript --vanilla analysis/maier_descriptive.R inputs/maier/maier_three_organ_counts.tsv.gz inputs/maier/GSE344069_metadata_chronicRW_RNAseq.csv.gz rebuilt
Rscript --vanilla analysis/organ_coverage_audit.R inputs rebuilt/shared_organ_coverage.tsv
Rscript --vanilla analysis/run_submission_stats.R . rebuilt/submission_stats
python3 analysis/audit_reds_selection.py . rebuilt/submission_stats
Rscript --vanilla analysis/arm_contrasts.R rebuilt/submission_stats rebuilt/revised_statistics
Rscript --vanilla analysis/rat_sensitivities.R inputs rebuilt rebuilt/revised_statistics
Rscript --vanilla analysis/reds_phase_contrasts.R rebuilt rebuilt/revised_statistics
```

The independent check reconstructs 132 eligible libraries and 44 animals. It verifies 42 count-level model rows, 308 leave-one-animal model rows and 28 independent variance-sum contrasts. The manuscript uses the phase-saturated REDs model. Archived additive-model results provide a sensitivity comparison.

## Current figure and table statistics

- `study_models.tsv` gives the within-study estimates, weights and population counts on TMM, upper-quartile and common-gene centered-log-ratio scales. In the rat study the arm contrast is 8-week treadmill training minus the sedentary comparator. In REDs it is Deficient minus Control, which compares higher with lower food-reward work requirements. Both REDs arms had wheel access. TMM and upper-quartile values are log₂ CPM. The centered-log-ratio values have cohort-specific reference sets.
- `cross_study.tsv` contains REDs-minus-MoTrPAC arithmetic differences, including within-study estimates and standard errors. Pointwise intervals combine HC3 variances under cohort independence and use approximate Satterthwaite degrees of freedom. These differences retain the species, intervention, handling and collection contrasts of their source studies. The sign switch is the same linear contrast as the difference for heart minus liver and shares inputs with both displayed relative estimates.
- `table_1.tsv` contains the twelve full-precision cells underlying the main table. The equality between the switch and the heart-minus-liver contrast was checked before rounding.
- `reds_direct_phase_contrasts.tsv` gives direct ZT17-minus-ZT05 arm-by-phase contrasts within each sex, the equal-sex phase contrast and the sex difference in the phase contrasts. The source has 3 animals per sex-by-arm-by-phase cell. These intervals use the saturated model with 16 residual degrees of freedom.

## MoTrPAC model checks

- `date_sensitivity.tsv` reports all 20 rats without date adjustment, 11 rats from four dates with both arms observed within sex, and all 20 rats with date fixed effects. The date-blocked models include sex-specific arm coefficients. The all-date model contains three unit-leverage observations and emits point estimates without HC3 intervals. The two sexes have disjoint collection dates.
- `leave_one_rat.tsv` and `leave_one_rat_summary.tsv` rerun the primary MoTrPAC cell-mean models after deleting one complete animal at a time. The original TMM-normalized values stay fixed to isolate sensitivity to model observations. The legacy result files contain the original equal-weight deletion checks on fixed TMM values, including the original additive REDs model.
- `qc_libraries.tsv` and `qc_by_organ_sex_arm.tsv` document RIN, 5′–3′ bias, globin percentage and UMI-duplicate percentage for 60 libraries. The extraction plate, library batch, sequencing batch and lane grouping are fixed within organ and differ across at least some organs.
- `qc_sensitivity.tsv` lists exploratory models with QC covariates centered and scaled within organ. For a paired contrast, organ-specific HC3 influence contributions for the same animal are differenced before calculating the variance. An alternate model includes differences in the paired QC measurements directly. `qc_covariate_diagnostics.tsv` gives variance inflation factors and design condition numbers. `qc_animal_leverage.tsv` retains individual model leverages. In lung, RIN equals 10.0 for 19 libraries and 9.7 for one library. The organ-specific lung QC model consequently includes a unit-leverage row. Any contrast containing its adjusted lung estimate has no HC3 interval under that model. QC covariate timing and causal role remain uncertain.
- `rat_cages.tsv` links each animal to source assignment and its registration cage identifier in the phenotype file. There are 17 distinct site/arrival/batch/cage keys. Three keys occur twice among study animals and two appear in both arms. These are registration records. Actual shared housing over intervention and individual assignment blocks could not be tracked.
- `design_audit.tsv` gives checks on cohort records, dates, high leverage and cage identifiers.

Pointwise intervals do not account for candidate, organ, sex or phase selection. They also depend on model assumptions and may have limited coverage in the small cells used here.
