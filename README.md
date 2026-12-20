# Lung, heart and liver RNA after exercise

This repository reproduces an earlier three-organ analysis of *Fads1* RNA. It pairs lung, heart and liver samples within 20 MoTrPAC rats and 24 REDs mice. The rat study compared eight weeks of treadmill training with sedentary handling. The mouse study compared higher and lower running requirements for food. Comparisons between studies are descriptive.

## Find the original analyses

| Analysis | Where to start |
| --- | --- |
| Lung–heart screen | [Original code and data](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/tree/acc046411e01d8872880790e50b2e9d22cc69fd0) · [Protein and RNA inputs](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/tree/acc046411e01d8872880790e50b2e9d22cc69fd0/inputs) |
| Three-organ RNA analysis | [Release and replay ZIP](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/releases/tag/three-organ-v1.0.0) · [Figures and source tables](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/tree/three-organ-v1.0.0/figures) · [Online supplement](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/blob/three-organ-v1.0.0/support/AJRCMB_Online_Supplement.pdf) |

The two analyses share animals. Figure and table numbers refer to the respective archived study. For a fixed copy of all three-organ files, use the [versioned source tree](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/tree/three-organ-v1.0.0).

## Check sample selection

- [Library map](results/library_map.tsv) links 132 RNA libraries to 44 animals. [Organ coverage](results/shared_organ_coverage.tsv) shows which tissues could be paired.
- The [REDs identifiers](results/submission_stats/reds_selection_public_identifiers.tsv) and [counts by stratum](results/submission_stats/reds_selection_by_stratum.tsv) document inclusion by sex, arm and collection phase.
- The [wheel-access library map](results/maier_library_map.tsv) covers a separate descriptive comparison. [Data provenance](PROVENANCE.md) lists the public inputs and their sources.

## Reproduce the analysis

Run the following commands from the repository root. The tested environment used Python 3.13 and R 4.5.3 with edgeR 4.8.2, limma 3.66.0, digest 0.6.39 and sandwich 3.1.1. See the [R session](results/session_info.txt) and [Python requirements](requirements.txt).

```sh
python3 -m pip install -r requirements.txt
sh replay.sh
```

The script verifies [file checksums](SHA256SUMS.txt), rebuilds the linked cohorts from the included counts and metadata, fits the models, and checks the estimates. Once the dependencies are installed, the replay runs offline. To choose a different output directory, run `sh replay.sh output-directory`.

| Output under `rebuilt/` | Contents |
| --- | --- |
| `revised_statistics/table_1.tsv` | Three-organ contrasts for the archived Table 1 |
| `figures/` | Figures 1, S1 and S2 in PDF and PNG format with their source tables |
| `revised_statistics/` and `submission_stats/` | Model estimates, sample diagnostics and sensitivity checks |
| `lipid_context/` | Lipid gene comparisons and cholesterol scores |

The scripts read selected reference tables in `results/`, `benchmark/results/` and `pathway/results/` to check reproducibility. The [statistical methods](notes/statistical_methods.md), [sensitivity analyses](notes/revision_statistics.md), [figure instructions](notes/figure_replay.md) and [lipid benchmark](notes/lipid_context.md) explain the outputs.

### Optional checks

Run these commands to regenerate the [additive-model benchmark](benchmark/README.md), cholesterol tables and precision analysis.

```sh
Rscript --vanilla benchmark/run_background.R . benchmark/inputs/historical_lipid308.tsv benchmark/inputs/ensembl_rat_mouse.tsv rebuilt/benchmark
Rscript --vanilla analysis/pathway_scores.R . pathway/inputs/reactome_v98_cholesterol.gmt rebuilt/pathway
Rscript --vanilla analysis/audit_background_precision.R . rebuilt/submission_stats
```

### Source-workbook comparisons

The [Many et al.](results/many/many_fads1_contrasts.tsv) and [van Rosmalen et al.](results/published/reds_published_fads1.tsv) comparison tables are included. To repeat the extractions, obtain the two workbooks separately and verify the [source records and checksums](notes/published_sources.md). After the main replay, replace the two example paths below with the local workbook paths.

```sh
mkdir -p rebuilt/many
python3 analysis/extract_many_endpoint.py /path/to/PASS1B_Lung_Supp_Data.xlsx rebuilt/many/published.tsv
Rscript --vanilla analysis/compare_many_endpoint.R . rebuilt/many/published.tsv benchmark/results/all_gene_results.tsv rebuilt/many
python3 analysis/extract_reds_published.py '/path/to/Table S2.xlsx' rebuilt/revised_statistics/study_models.tsv rebuilt/reds_published_fads1.tsv
```
