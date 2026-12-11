# Data provenance and attribution

The animal and library identifiers in this archive originate in public records. The included gene-level matrices and metadata are sufficient for the count-level replay. The [MoTrPAC and REDs manifest](inputs/source_manifest.tsv) and the [Maier manifest](inputs/maier/source_manifest.tsv) record the input files, sources, and checksums.

| Source | Files and use |
| --- | --- |
| [MoTrPAC, GSE242354](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242354) | Pinned public phenotype, RNA metadata, and lung, heart and liver raw count R objects from [MotrpacRatTraining6moData](https://github.com/MoTrPAC/MotrpacRatTraining6moData/tree/6d7ddad7085e45230c3f65311a0797636c25f1bc). Cite the [MoTrPAC Study Group](https://doi.org/10.1038/s41586-023-06877-w). |
| [REDs, GSE243060](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243060) | Public raw count matrix and series metadata used to link records within animals and identify sex and collection phase. Cite [van Rosmalen et al.](https://doi.org/10.1016/j.cmet.2024.08.001). |
| [Maier, GSE344069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE344069) | Public library metadata and a derived matrix containing the complete gene background for 72 lung, heart and liver libraries. This is a descriptive comparison under a separate wheel-access and housing exposure. Cite [Maier et al.](https://doi.org/10.1016/j.cell.2026.09.044). |
| [Reactome](https://reactome.org/) and [Ensembl](https://www.ensembl.org/) | Frozen [release 98](https://reactome.org/about/news/299-version-98-released) rat lipid membership, [cholesterol-biosynthesis pathway](https://reactome.org/content/detail/R-RNO-191273), and [Ensembl Compara](https://www.ensembl.org/info/website/tutorials/compara.html) release 116 rat–mouse ortholog mappings. The [benchmark](benchmark/README.md) describes the held-fixed annotation and filters. |
| Published comparison workbooks | Upstream spreadsheets and exact worksheet locators are listed in [published source notes](notes/published_sources.md). Download the workbooks from their providers to repeat the extraction. |

The [Maier upstream count workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344069/suppl/GSE344069_raw_counts_chronicRW_RNAseq.xlsx) has SHA-256 `ad1e065e61c43929b84127d5aa76b9f2ab1f97fb7d0708829fa0fbbd5addce9a`. With the R package `readxl`, pass the workbook instead of the bundled subset as the first argument to `analysis/maier_descriptive.R` to recreate that subset. The reader identifies columns from the frozen library metadata.

Upstream materials retain their source terms. Consult the [MoTrPAC repository's licensing statement](https://github.com/MoTrPAC/MotrpacRatTraining6moData/tree/6d7ddad7085e45230c3f65311a0797636c25f1bc#licenses), [Reactome's licensing statement](https://reactome.org/license) and the original dataset records when redistributing upstream materials.
