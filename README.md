# Three-organ *Fads1* RNA reanalysis

Code and supporting material for the Research Letter *The Liver Shapes Cross-Study Comparisons of Lung-Relative Fads1 RNA*.

[Versioned release and download](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/releases/tag/three-organ-v1.0.0) · [Online Supplement (PDF)](support/AJRCMB_Online_Supplement.pdf) · [Data provenance](PROVENANCE.md)

The analysis starts with public gene-level RNA-seq counts. It pairs lung, heart and liver within each of 20 MoTrPAC rats and 24 REDs mice. The respective contrasts are eight-week treadmill training versus sedentary control, and higher versus lower work requirement for food reward. The between-study differences are descriptive. The Maier wheel-access dataset supplies a separate descriptive comparison.

## Figures and tables

| Display | Files |
| --- | --- |
| Figure 1, organ-specific arm contrasts | [PDF](figures/AJRCMB_Figure_1_Fads1.pdf) · [PNG](figures/AJRCMB_Figure_1_Fads1.png) · [source TSV](figures/AJRCMB_Figure_1_Fads1_source.tsv) |
| Table 1, between-study differences | [Source TSV](results/revised_statistics/table_1.tsv) · [full contrast results](results/revised_statistics/cross_study.tsv) |
| Online Supplement | [PDF](support/AJRCMB_Online_Supplement.pdf) · [Word](support/AJRCMB_Online_Supplement.docx) |
| Figure S1, individual heart-minus-liver values | [PDF](figures/AJRCMB_Figure_S1_Heart_Liver.pdf) · [animal values](figures/AJRCMB_Figure_S1_Heart_Liver_source.tsv) · [mean values](figures/AJRCMB_Figure_S1_Heart_Liver_means.tsv) |
| Figure S2, comparator sensitivity across lipid genes | [PDF](figures/AJRCMB_Figure_S2_Lipid_Benchmark.pdf) · [gene values](figures/AJRCMB_Figure_S2_Lipid_Benchmark_source.tsv) · [histogram bins](figures/AJRCMB_Figure_S2_Lipid_Benchmark_bins.tsv) |
| Supplementary models and audits | [Sex and phase models](results/revised_statistics/study_models.tsv) · [sample linkage](results/library_map.tsv) · [REDs inclusion audit](results/submission_stats/reds_selection_by_stratum.tsv) · [date and QC checks](results/revised_statistics/) · [lipid and cholesterol models](results/lipid_context/) |
| Published contrasts used for comparison | [Many](results/many/many_fads1_contrasts.tsv) · [van Rosmalen](results/published/reds_published_fads1.tsv) · [source locators and hashes](notes/published_sources.md) |

Figure 1 and Table 1 use the phase-saturated REDs model. The Figure 1 download shows the reproducible statistical panel with text organ labels. Archived additive results are retained for the documented model checks. [Statistical methods](notes/revision_statistics.md) · [Figure sources](notes/figure_replay.md)

## Reproduce the analysis

Download and extract the replay ZIP from the [versioned release](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/releases/tag/three-organ-v1.0.0), or check out the tag `three-organ-v1.0.0`. Run the commands from the archive root. The replay uses the included frozen inputs. The source-workbook comparisons described below use files obtained separately.

The tested environment used R 4.5.3 with Bioconductor 3.22, edgeR 4.8.2, limma 3.66.0, digest 0.6.39 and sandwich 3.1.1. Install the Python dependencies in an environment with Python 3.13. The [core](results/session_info.txt) and [supplementary](results/submission_stats/session_info.txt) R sessions record other package versions.

```sh
python3 -m pip install -r requirements.txt
sh replay.sh
```

The script validates `SHA256SUMS.txt`, reconstructs the animal and library sets, reruns the count-based models and sensitivity checks, and regenerates Figure 1, Table 1, and the supplementary figures in `rebuilt/`. Use `sh replay.sh other-output-directory` for a separate run. Frozen figure and table sources are listed above.

### Source-workbook comparisons

The processed comparison results are included. To extract them again, obtain `PASS1B_Lung_Supp_Data.xlsx` and the REDs `Table S2.xlsx` from the [publisher and dataset links](notes/published_sources.md). Check the documented workbook hashes before running:

```sh
mkdir -p rebuilt/many
python3 analysis/extract_many_endpoint.py /path/to/PASS1B_Lung_Supp_Data.xlsx rebuilt/many/published.tsv
Rscript --vanilla analysis/compare_many_endpoint.R . rebuilt/many/published.tsv benchmark/results/all_gene_results.tsv rebuilt/many
python3 analysis/extract_reds_published.py '/path/to/Table S2.xlsx' rebuilt/revised_statistics/study_models.tsv rebuilt/reds_published_fads1.tsv
```

## Earlier lung–heart analysis

The [historical lung–heart version](https://github.com/CHENMING0610/ajrcmb-lung-exercise-reanalysis/tree/acc046411e01d8872880790e50b2e9d22cc69fd0) remains accessible at its fixed commit. It used overlapping MoTrPAC records and has its own manuscript figure and table numbering.
