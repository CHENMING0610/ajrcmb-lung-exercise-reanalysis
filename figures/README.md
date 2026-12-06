# AJRCMB Figure Source and Rendering

The figure bundle renders with Python 3.10+ and Matplotlib 3.10.6. Run `python render_figures.py` from any working directory. The script reads the TSV files beside it and renders five 600 dpi PNGs and the vector main figure PDF.

| Figure | Exact plotting data and selection |
|---|---|
| 1 | `data/raw_TMM_paired_rna_tissue_training_contrasts.tsv`: Fads1, equal-sex lung, heart and paired difference, estimate and pointwise HC3 interval columns. |
| S1 | `data/figure_s1_source.tsv`: both genes and both cohorts, estimate and pointwise HC3 interval columns. |
| S2 | The data for Figure 1 and `data/paired_lipid_contrasts.tsv`, using the lung, heart and lung-minus-heart log₂ peak-area ratio contrasts and intervals. |
| S3 | `data/Fads1_direct_phase_contrasts.tsv`, three ZT16−ZT4 rows with role `primary`, and `data/Fads1_lung_heart_comparison.tsv`, the paired rats and two mouse estimates, with both sexes for the wheel-access tissue comparison. |
| S4 | `data/paired_sample_values.tsv`: Fads1 within-rat tissue differences across the four sex-by-training strata. Display positions use deterministic horizontal offsets. |

The current innovation audit supplied the first three summary files and the animal-level values. The feeding follow-up supplied the two S3 source tables. Numeric coordinates are read at archived precision. Figure labels are rounded only for display. The S4 figure script verifies 20 distinct rat identifiers, five rats per stratum, reconstruction of each animal's paired value and reproduction of the Figure 1 equal-sex paired contrast from the animal-level values.
