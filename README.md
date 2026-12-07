# AJRCMB lung exercise reanalysis

This repository contains the core code and machine-readable records for the Research Letter *Does the Fads1 RNA response to endurance training differ between rat lung and heart?* The article's Online Supplement contains the complete supporting methods, figures and tables. Repository file names and historical plot numbers remain stable for reproducibility.

## Run the core analysis

From the repository root, choose a new output directory.

```sh
shasum -a 256 -c SHA256SUMS.txt  # macOS
# sha256sum -c SHA256SUMS.txt    # Linux
Rscript --vanilla run_core.R replay
cat replay/verification.txt
```

Tested with R 4.5.3, Bioconductor 3.22, edgeR 4.8.2, DESeq2 1.50.2, limma 3.66.0 and statmod 1.5.1. The core checks regenerated estimates against `expected/` at a tolerance of 10⁻⁸. See `results/session_info.txt` for the recorded R session.

## Plotting and reference checks

- [Historical figure code and plotting inputs](figures/README.md)
- [Mouse lung count-matrix replay](context/S1_mouse_wheel/README.md)
- [Rat lung reference audit](context/S10_lung_atlas/README.md)
- [Provenance and upstream source links](PROVENANCE.md)

The full hashes and model outputs support reproduction. Published table and figure numbers are defined in the Online Supplement.
