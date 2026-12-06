# Whole-lung RNA contrasts in the mouse running-wheel study

This branch rebuilds all 12 estimates and pointwise 95% confidence intervals in Supplement Table S1. It uses 24 whole-lung RNA libraries from the mouse chronic exercise atlas. There are three libraries per combination of sex, wheel access or sedentary control, and collection phase. The primary group contrast combines individual housing with wheel access versus group housing without wheels. Estimates describe that bundled exposure. The model treats the libraries as independent. Cage identities and animal linkage were unresolved in the public records used here.

## Inputs and method

- `lung_counts.tsv.gz` is the 24-column whole-lung subset of the submitted count workbook. It retains all 25,859 submitted feature rows. The source audit checked all 620,616 integer entries against the original workbook.
- `libraries.csv` supplies public library labels, GEO sample accessions, and group, sex, and phase assignments. These are library-level identifiers. Source metadata and GEO SOFT labels agreed for all 24 libraries.
- `mouse_orthologs.tsv` is the frozen candidate and PI mapping ledger. Unique rat and mouse orthology edges use a shared human Entrez anchor and a unique mouse Ensembl feature. The score uses 62 of 63 fixed PI members after expression eligibility was applied. The mapping ledger preserves the entry excluded by eligibility or mapping.
- `expected_contrasts.tsv` records the archived unrounded values. The replay verifies their ordering and numerical agreement at a relative tolerance of 10⁻⁹.

The replay uses edgeR TMM normalization with original library sizes retained. The normalization background requires CPM ≥ 1 in at least three libraries. Gene values are log₂ CPM with a prior count of 0.5. The PI score averages gene-wise z scores across eligible orthologs. Each outcome has a separate mean for each sex–exposure–phase combination. The four contrasts average sexes equally and, for the overall exposure contrast, also average phases equally. Pointwise intervals use HC3 and a t reference distribution with 16 residual degrees of freedom. The script writes the estimates, the modeled library values, the eligibility ledger, and the R session record.

Tested using R 4.5.3 and edgeR 4.8.2.

## Public provenance

Maier G, Hariharan M, Ramasamy RK, et al. Multi-omics atlas of chronic exercise. *Cell*. Published online October 15, 2026. [Article DOI](https://doi.org/10.1016/j.cell.2026.09.044) · [GEO GSE344069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE344069)

| Public source | SHA-256 used in source audit |
| --- | --- |
| [Submitted raw-count workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344069/suppl/GSE344069_raw_counts_chronicRW_RNAseq.xlsx) | `ad1e065e61c43929b84127d5aa76b9f2ab1f97fb7d0708829fa0fbbd5addce9a` |
| [Library metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344069/suppl/GSE344069_metadata_chronicRW_RNAseq.csv.gz) | `f1cbb90d0ba6f3caa62e2d33b66a2dc3e71dce652524e0e52efac807ff32fea8` |
| [GEO SOFT file](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344069/soft/GSE344069_family.soft.gz) | `8b1ce2ca8b852d5f5b39757aaf9a9bc1e2a8caa586528d791f10256d2e76d768` |

Frozen files here subset or transform the upstream records. [Author’s processed data collection, CC BY 4.0](https://doi.org/10.17632/pnh3ndbgrd.1) · [Reactome rat phosphatidylinositol metabolism](https://reactome.org/content/detail/R-RNO-1483255) · [NCBI orthologs](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/how-tos/genes/get-gene-orthologs/)
