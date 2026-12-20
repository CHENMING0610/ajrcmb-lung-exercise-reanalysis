# Descriptive reference-organ background

The benchmark starts with the historical 308-slot Reactome v98 rat lipid family in [historical_lipid308.tsv](inputs/historical_lipid308.tsv). The earlier [paired lipid table](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/blob/acc046411e01d8872880790e50b2e9d22cc69fd0/expected/S12_lipid308.tsv) has the same 308 stable rat Ensembl IDs. The frozen family also records symbols for 13 slots without a symbol in the paired table. Symbols support labeling and the exact-symbol sensitivity. The primary join uses stable IDs.

The forward rat-to-mouse BioMart table uses Ensembl release 116, as reported by the Ensembl REST release endpoint during retrieval. The exact query is in `inputs/ensembl_query.xml`. The pinned export has 63,588 data rows. The primary mapping keeps unique, high-confidence `ortholog_one2one` pairs and requires each retained rat and mouse count ID to occur uniquely. The exact-symbol sensitivity does not assert orthology. The 218-gene primary background contains the expressed subset of the 254 official mappings. Both Fads1 and Cyp4b1 enter the background. The alternative exact-symbol background has 255 eligible genes.

BioMart endpoint: https://www.ensembl.org/biomart/martservice
Ensembl release endpoint: https://rest.ensembl.org/info/data?content-type=application/json
Ensembl orthology documentation: https://jun2026.archive.ensembl.org/Help/View?id=578

The three-organ analysis uses the phase-saturated REDs model. Run `sh replay.sh` from the repository root to recalculate the primary outputs and Figure S2. The archived additive REDs fit in this directory supports the model sensitivity comparison. Run this command from the repository root to regenerate the additive fit and the tables listed below.

```sh
Rscript --vanilla benchmark/run_background.R . benchmark/inputs/historical_lipid308.tsv benchmark/inputs/ensembl_rat_mouse.tsv rebuilt/benchmark
```

The additive script reuses the count-level input checks, paired library maps, and model-design code. It checks the Fads1 contrasts and intervals for TMM and upper-quartile normalization against the archived additive fit. The replay writes the phase-saturated fit and additive-model comparisons to `rebuilt/lipid_context/`. The [archived results](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/tree/three-organ-v1.0.0/results/lipid_context) remain available for comparison.

- `mapping_and_expression_audit.tsv` retains all 308 gene slots for each mapping. It gives the gene IDs, six raw-CPM detection counts and eligibility.
- `eligibility_counts.tsv` tallies each disposition.
- `all_gene_results.tsv` gives within-study group contrasts, between-cohort differences and pointwise intervals for each eligible gene and sensitivity.
- `candidate_results.tsv` retains Fads1 and Cyp4b1 side by side.
- `background_summary.tsv` provides counts, distribution quantiles and point-estimate sign changes between reference organs.

The cross-study quantity B is the REDs group contrast minus the MoTrPAC group contrast. Subtracting B(lung−heart) from B(lung−liver) gives B(heart−liver). Absolute magnitude ranks compare estimates across measured related genes. They are descriptive and neither adjust for selection nor measure comparative strength of evidence. The sign-change counts concern point estimates irrespective of interval width.
