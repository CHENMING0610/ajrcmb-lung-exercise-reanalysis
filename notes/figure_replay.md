# Figure sources and verification

Use `analysis/render_revised_figures.py` from the repository root after running the core analysis and lipid benchmark. Python 3.13, Matplotlib 3.10.6, NumPy 2.3.5 and SciPy 1.16.3 were used for the saved figures. Rendering may vary across platforms and package versions.

```sh
python3 analysis/render_revised_figures.py \
  --animal-values rebuilt/animal_values.tsv \
  --model-results rebuilt/submission_stats/sex_and_phase_models.tsv \
  --lipid-benchmark rebuilt/lipid_context/benchmark_reference_switch_ranks.tsv \
  --output-dir rebuilt/figures
```

| Figure | Data plotted | Verification |
|---|---|---|
| 1 | Six TMM-normalized within-study estimates with HC3 pointwise 95% intervals. MoTrPAC uses arm × sex; REDs uses arm × sex × collection phase. Sexes and the REDs collection phases within each sex carry equal weight. | The renderer independently computes each estimate and standard error from the arm-cell means and variances for the 44 animals. Estimates, standard errors and confidence limits agree to 1 × 10⁻¹². REDs heart is +0.215 [−0.017, +0.446] after rounding. |
| S1 | One point per animal for heart normalized log₂ CPM minus liver normalized log₂ CPM, with an unadjusted mean and Student t interval by sex and arm within each panel. | Panels A, B and C have 20, 12 and 12 animals. The 12 summary markers match the 12 animal cells, and both REDs panels have the same vertical scale. |
| S2 | Absolute values of the equally sex-weighted REDs-minus-MoTrPAC heart-minus-liver contrast. The source table also records the signed estimates and pointwise intervals from the phase-saturated REDs model. | The 18 bin counts sum to 218. All point estimates agree with the earlier additive-model magnitude inputs to 1 × 10⁻¹², with identical bin totals and identical 15 cholesterol-score members. Fads1 ranks 30/218 and Cyp4b1 ranks 141/218. |

The `figures/` directory contains one `_source.tsv` per current figure. Figure S1 also has a `_means.tsv` and Figure S2 a `_bins.tsv`. Figure 1 uses the phase-saturated REDs model; the exact lower endpoint of the REDs heart interval is −0.0167528 before rounding.

The three PDFs use 6.36-inch-wide vector artwork with embedded fonts. A 600-dpi PNG accompanies each PDF for manuscript embedding.
