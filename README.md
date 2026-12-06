# Paired lung–heart Fads1 RNA reanalysis

This repository documents the core analyses for *Paired lung–heart contrasts in Fads1 RNA after endurance training in rats*. The work reuses the MoTrPAC young-adult rat cohort. It estimates the difference between lung and heart training contrasts at the terminal endpoint, using both tissues from the same rat.

For *Fads1*, the equal-sex-weighted paired lung-minus-heart training contrast was
−0.333 log₂ CPM (pointwise 95% HC3 interval −0.503 to −0.162). The two broader
testing families yielded BH q = 0.0594 (308 lipid candidates, 295 testable) and
q = 0.128 (13,864 genes). These exploratory estimates use candidates screened in
the same cohort. See the [paired estimates](results/S5_paired_RNA.tsv) and
[multiplicity results](results/S12_candidates.tsv).

## Reproduce the core analysis

Run these commands from the repository root. Use a new directory name for each replay.

```sh
# macOS
shasum -a 256 -c SHA256SUMS.txt
# Linux
# sha256sum -c SHA256SUMS.txt

Rscript --vanilla run_core.R replay
cat replay/verification.txt
```

We tested R 4.5.3, Bioconductor 3.22, edgeR 4.8.2, DESeq2 1.50.2, limma 3.66.0 and statmod 1.5.1. On R 4.5.x, install the dependencies from the repository root with:

```sh
Rscript -e 'if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org"); BiocManager::install(version = "3.22", ask = FALSE); BiocManager::install(c("edgeR", "DESeq2", "limma", "statmod"), ask = FALSE, update = FALSE)'
```

The analysis runs offline once the dependencies are available. It fits the models from [frozen inputs](inputs/) and checks numerical agreement with [archived results](expected/) at a tolerance of 10⁻⁸. The repository includes a [reference replay](results/) and its [R session information](results/session_info.txt).

| Output | Result files |
| --- | --- |
| Rat identities and group assignments | [RNA20 lung, heart and protein crosswalk](results/crosswalk_rna20_lung_heart_protein.tsv) and [four additional protein animals](results/crosswalk_protein_only4.tsv) |
| Recorded RNA technical batches | [Extraction, library, sequencing and lane balance](results/rna_batch_balance.tsv) |
| Figure 1 and Table S5 | [Tissue estimates](results/Figure1_source.tsv), [paired and sex-specific contrasts](results/S5_paired_RNA.tsv), [per-animal values including Figure S4](results/Figure1_animal_values.tsv) |
| Table S5 sensitivity analyses | [Normalization and prior-count sensitivity](results/S5_normalization_sensitivity.tsv), [leave-one-rat and registration-cage restrictions](results/S5_influence.tsv) |
| Table S12 | [Candidate results](results/S12_candidates.tsv), [frozen 308-member lipid family](results/S12_lipid308.tsv), [13,864-gene RNA family](results/S12_dual_tissue.tsv) |
| Table S2, formerly Table 1 in the working draft | [Candidate results](results/S2_Table1_candidates.tsv), [RNA20 results](results/S2_RNA20_all_features.tsv), [protein20 results](results/S2_protein20_all_features.tsv), [protein24 results](results/S2_protein24_all_features.tsv) |

## Sample and model definitions

The source protocol planned to select six animals per sex-by-training cell for protein profiling and to use a subset of five for genomic and metabolomic assays. The archived 24 lung protein samples and 20 paired RNA samples match those planned per-cell totals. Four animals have lung protein measurements without released lung or heart RNA metadata rows. The original roster identifying how these four animals were chosen for assay-specific subsampling was unavailable. The RNA20 animals contribute paired terminal lung and heart samples and endpoint lung protein measurements. [MoTrPAC supplementary methods, Selection of animals for molecular assays](https://static-content.springer.com/esm/art:10.1038%2Fs41586-023-06877-w/MediaObjects/41586_2023_6877_MOESM1_ESM.pdf)

The RNA tissue comparison uses separate trimmed mean of M values (TMM) normalization in each tissue, with a background of genes at CPM ≥1 in at least three libraries and fixed original library sizes. The outcome is each rat’s lung minus heart log₂ CPM. The model estimates a male and a female trained-minus-control difference for that outcome and weights them equally. HC3 t intervals are pointwise and treat the candidate list as fixed for computation. Candidate selection used the same lung observations. The two-candidate BH adjustment addresses the final two tests. The broader comparisons keep the original 308-member lipid denominator, with 295 testable comparisons, and separately assess 13,864 genes count-eligible in both tissues. These are same-cohort, post hoc comparisons.

The original lung RNA fit in Table S2 uses a sex-plus-training DESeq2 Wald model and BH with a denominator of 15,893, of which 15,886 gave valid P values. The two lung protein fits use limma robust empirical Bayes and the same 10,344 features in the matched 20-animal and complete 24-animal groups. Protein estimates retain the source standardized common-reference TMT scale.

Both arms share their recorded extraction plate, library batch, sequencing batch and lane pair within each tissue. Lung and heart use different recorded technical batches. A fixed additive tissue offset cancels in the direct contrast. A technical effect associated with training within a tissue could influence the contrast. Collection dates partially overlap across arms within sex. Registration cage records support sensitivity checks for observed registration overlap. Animal allocation-block and intervention-period cage histories remain unavailable.

## Reproduce the figures

The Python renderer recreates Figure 1 and Figures S1–S4 from the [figure input tables](figures/data/), with selection rules in [the figure guide](figures/README.md). The core R replay independently regenerates the RNA estimates for Figure 1 and the individual rat expression contrasts used in Figure S4. Figures S1–S3 use archived derived plotting tables from the external mouse, lipid and feeding analyses.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r figures/requirements.txt
python figures/render_figures.py
```

The tested version is Python 3.13 with Matplotlib 3.10.6. The script creates five 600 dpi PNGs and a vector Figure 1 PDF in `figures/`.

## Check the external context

- [Table S1 mouse wheel-access RNA](context/S1_mouse_wheel/README.md) gives a
  replay of the endpoint contrast. Wheel access and housing differ together.
- [Table S10 rat lung cell reference](context/S10_lung_atlas/README.md) checks
  the reported baseline capillary endothelial ranks and transcript fractions from
  frozen lineage-level counts. The four control labels have unresolved animal
  identities in the public record.

## Provenance and scope

See [provenance and attribution](PROVENANCE.md), the [source inventory](references/source_manifest.tsv) and the [supplement coverage map](references/supplement_coverage.tsv). The core workflow starts from released MoTrPAC RNA count matrices and processed TMT quantities. Raw-read alignment, original mass-spectrometry quantification and the upstream workflows of other ancillary analyses fall outside this replay. The S10 audit starts from frozen aggregated counts.
