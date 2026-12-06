# Lung reference audit for Supplement Table S10

`cell_type_totals.tsv` contains derived counts for the two candidate genes, total library UMIs, cell counts, and detected-cell counts by annotated fine cell type and reference unit. The rat reference uses four source-author control tags from a pulmonary arterial hypertension atlas. The A/B technical captures were combined within each tag. The crosswalk from these four tags to individual rats is unresolved. The human reference uses histologically normal lung tissue from three surgical donors. Unit labels D1, D2, and D3 denote reference strata. The file contains aggregate counts and no per-cell records.

`audit.py` recomputes CPM and ranks eligible fine cell types separately by gene, species, and unit. Eligibility requires at least 20 cells in every analyzed unit of that species. Rat fractions use captured *Fads1* UMIs in `gCap` plus `gCap ERG` as the numerator and captured *Fads1* UMIs across all 44 rat cell labels as the denominator. The denominator includes labels outside the rank coverage rule. The script verifies the four displayed fractions and the highest eligible candidate ranks. The column `gene` uses consistent rodent-style analysis keys across species. They refer to their orthologous symbols *FADS1* and *CYP4B1* in the human rows.

This audit starts at the released, frozen cell-type totals. It does not rerun the original barcode selection, HDF5 UMI aggregation, or alignment. The rat and human atlases describe baseline reference expression. They do not measure training responses, absolute cell proportions, or training-related shifts in per-cell expression.

## Public provenance

- Cober ND, McCourt E, Godoy RS, et al. *Cardiovasc Res*. 2025;121:2095–2112. [Article DOI](https://doi.org/10.1093/cvr/cvaf146) · [GEO GSE307675 and the raw source files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307675)
- Travaglini KJ, Nabhan AN, Penland L, et al. *Nature*. 2020;587:619–625. [Article DOI](https://doi.org/10.1038/s41586-020-2922-4) · [Human lung droplet expression matrix](https://cells.ucsc.edu/stanford-czb-hlca/droplet/exprMatrix.tsv.gz)

| Public input | SHA-256 in source aggregation receipt |
| --- | --- |
| `GSE307675_cell_metadata.tsv.gz` | `e03c6fdfcb2bded0c852d0414f797573f20729aa82219a812dfbdcb16cee2f37` |
| `GSM9285300_filtered_feature_bc_matrix_libA_1.h5` | `79eec8f9b11835e73f2a10aef40792b9784544350593d0474d227121d35ed132` |
| `GSM9285302_filtered_feature_bc_matrix_libB_1.h5` | `40ac423a647e629f7d0a75a13a98d6dba735ab90b734cb699630623cc0eff9a6` |
| `GSM9285304_filtered_feature_bc_matrix_libA_2.h5` | `6c912cbf0c0b94ec1e18b759f8644b16a43f468820b2274dd0070deecb64fd52` |
| `GSM9285306_filtered_feature_bc_matrix_libB_2.h5` | `14ed8a5135aee557f243c54ae628fc5e805e7026b652e65bcc8c845661416fa4` |
| Human `exprMatrix.tsv.gz` | `f29a2418f7404c94f8c904c4db769f9697d94c0eab8b2136255afadc9fa1107a` |
