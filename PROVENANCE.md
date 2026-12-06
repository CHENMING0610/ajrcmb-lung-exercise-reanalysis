# Data provenance and attribution

The MoTrPAC Study Group generated and released the adult rat data used here. Cite the consortium’s 2024 Nature study when reusing the rat data. [MoTrPAC Study Group, *Temporal dynamics of the multi-omic response to endurance exercise training*](https://doi.org/10.1038/s41586-023-06877-w)

| Material | Provenance and changes | Terms |
| --- | --- | --- |
| RNA counts, normalized lung and heart RNA, RNA library metadata, normalized lung TMT measurements and protein metadata | Released copies from MoTrPAC `MotrpacRatTraining6moData` v2.0.0 at the pinned commit `f831a4fe421ec11687640452484a8247137aa74a`. The included upstream R objects retain their original bytes. | MoTrPAC data CC BY 4.0. [Pinned source and license details](https://github.com/MoTrPAC/MotrpacRatTraining6moData/tree/f831a4fe421ec11687640452484a8247137aa74a#licenses) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| Phenotype and analysis sample sheets | The six-field phenotype projection retains 64 vials relevant to the core analysis. The separate lung RNA and lung protein sample design files retain the analysis subsets and the fields needed for the replay. The included reconstruction script can recreate the projection from the pinned public PHENO input. | MoTrPAC-derived data attributed under CC BY 4.0. [PHENO fields](https://motrpac.github.io/MotrpacRatTraining6moData/reference/PHENO.html) |
| Lipid metabolism membership | The frozen candidate universe incorporates rat Reactome v98 membership for metabolism of lipids (R-RNO-556833), linked to study features in the authors’ reanalysis. | Reactome annotation data CC0. [Reactome v98](https://reactome.org/about/news/299-version-98-released) · [Reactome license](https://reactome.org/license) |
| External pulmonary RNA and lipid figure inputs | Selected numeric results from the authors’ analyses of published datasets are distributed as plotting tables. The source accessions and comparison coverage are listed separately. | Source repositories retain their applicable terms. [Supplement coverage](references/supplement_coverage.tsv) |
| Reanalysis workflow and statistical outputs | R model runner, Python plotting script, recorded model outputs and validation tables are the manuscript authors’ reanalysis materials. | Upstream dataset terms apply to source data. No additional software license is supplied for the author analysis code. |

The [source inventory](references/source_manifest.tsv) records the freeze and SHA-256 of the exact retained input and expected files. To re-create the six-field phenotype projection from the upstream public release, verify the complete PHENO input against its SHA-256 in that inventory and run:

```sh
Rscript --vanilla derive_phenotype.R PHENO.rda reconstructed_phenotype_animal_fields.tsv
cmp reconstructed_phenotype_animal_fields.tsv inputs/phenotype_animal_fields.tsv
```

The RNA sequencing data are archived separately at [GEO GSE242354](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242354).
