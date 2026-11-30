# Rat lung exercise multi-omics reanalysis

Analysis files for the AJRCMB research letter on Cyp4b1 and Fads1. The rat comparison is eight-week treadmill training minus sedentary control. The protein20 model is restricted to the 20 animals also assayed by RNA-seq. Protein24 includes those same 20 animals.

**Repository status.** Private during preparation and peer review. Release a public version after acceptance, once the author group confirms attribution and what can be redistributed.

## Reproduce the main results

The checked environment used R 4.5.3 with DESeq2 1.50.2, limma 3.66.0, edgeR 4.8.2, statmod 1.5.1 and sandwich 3.1.1, plus Python 3.13. Install R and these R packages in a compatible environment. Install the Python packages in an isolated environment.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
AJRCMB_PYTHON=.venv/bin/python sh reproduce.sh
AJRCMB_PYTHON=.venv/bin/python sh reproduce.sh with-cages
```

The last command also refits all eight registered-cage sensitivity subsets for RNA20. Either command uses the inputs in the repository and writes regenerations into `replay/`. It verifies input SHA256 hashes, refits the original rat RNA20 and both protein models, confirms all 10,344 feature-level q values and effective sample counts in each protein model, and recalculates the fixed programs and conditional models. It checks the strict cross-layer intersection against the refits, reruns the candidate follow-up and mouse contrasts, verifies the main baseline cell summaries from their frozen pseudobulk inputs, and rebuilds Figures 1 and 2. Key checks are 167 RNA20, 104 protein24 and 60 protein20 features at the original q < 0.05 threshold, with two dual decreases among the 308 broad-lipid members.

## Figure and table sources

- **Figure 1.** `replay/gene/original_gene_effects.tsv` provides the rat DESeq2 RNA and limma protein estimates, pointwise intervals and original-family q values.
- **Figure 2.** `data/derived/figure_2_source.tsv` contains the four plotted estimates and their limits. The replay refits rat contrasts from the raw lung count matrix and takes the mouse contrasts from the refit wheel-access model. Within each cohort, features with CPM ≥ 1 in at least three samples are used to estimate TMM factors with the original library sizes. Expression is log₂ CPM with a prior count of 0.5. The rat estimates weight sexes equally. The mouse estimates weight sex and sampling-phase strata equally. Intervals are pointwise HC3 t intervals. The mouse contrast compares individual housing with wheel access against sedentary group housing. The regenerated source, PDF and PNG are written under `replay/figures/`.
- **Supplementary Table S1.** `data/derived/mouse_results/mouse_wheel_contrasts.tsv` contains all twelve mouse estimates for both genes and the PI score, with interval limits. The corresponding replay is `replay/mouse/mouse_wheel_contrasts.tsv`.

## Original inputs and derived results

- `data/frozen/` contains native MoTrPAC lung count and standardized protein matrices, the original GSE344069 lung count slice, selected sample metadata, and the frozen rosters, eligibility and model reference tables. These processed research inputs are the starting point for the reported reanalysis.
- `data/derived/` contains the candidate estimates and diagnostics, mouse results, the baseline cell reference, and supporting analysis tables. The original per-feature model tables are preserved under `data/frozen/workspace/analysis_primary` and `data/frozen/workspace/analysis_followup`.
- `data/upstream_sources.tsv` identifies the exact original public assets by URL, byte size and SHA256. The full mouse workbook includes other tissues and can be retrieved with `python3 scripts/fetch_inputs.py mouse-original`. The deposited sequencing reads and mass spectrometer files stay available at their original accessions. The replay starts at the deposited count and reference-ratio matrices.

The default baseline cell check uses per-unit pseudobulk measurements, with both reference species and the original score summaries frozen. To rerun the candidate cell localization from original cell matrices, retrieve the pinned sources (about 275 MiB), then run:

```sh
.venv/bin/python scripts/fetch_inputs.py cell-reference
.venv/bin/python scripts/two_gene_cell_reference.py data/frozen replay/cell_reference
```

The old early-exploration, RNA50 and pathway sensitivity branches are historical context. Supporting result tables are included where cited. Those branches use separate execution environments and are outside the standalone entry point.

## Source attribution

MoTrPAC rat data use `MotrpacRatTraining6moData` 2.0.0 at commit `f831a4fe421ec11687640452484a8247137aa74a`. Its documentation identifies the package data as CC BY 4.0. Public accessions are GSE242354 for RNA and MSV000092911 for global proteomics. [Pinned data package and license](https://github.com/MoTrPAC/MotrpacRatTraining6moData/blob/f831a4fe421ec11687640452484a8247137aa74a/README.md#licenses) · [MoTrPAC lung study](https://doi.org/10.1165/rcmb.2025-0249OC) · [Proteomics deposit](https://doi.org/10.25345/C5R78603Q)

Mouse lung counts are a lossless selection of the 24 lung libraries in the author-provided workbook at GSE344069. The wheel-access contrast includes the difference in housing. Baseline cell references are Cober et al. and Travaglini et al. [Mouse study](https://doi.org/10.1016/j.cell.2026.09.044) · [GSE344069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE344069) · [Rat reference GSE307675](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307675) · [Human lung atlas](https://doi.org/10.1038/s41586-020-2922-4)
