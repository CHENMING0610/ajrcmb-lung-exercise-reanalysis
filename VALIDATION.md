# Reproduction checks

The revised package was run from a fresh extraction on 30 November 2026. The `with-cages` entry point verified 98 input and derived-file checksums and rebuilt both figures.

| Analysis | Result |
|---|---|
| Rat RNA20 | 15,886 valid tests in the 15,893-gene family, with 167 at q < 0.05. Both candidates remained negative in all eight refit registered-cage subsets. |
| Rat full protein24 | 10,344 tested and 104 at q < 0.05. |
| Rat matched protein20 | 10,344 tested and 60 at q < 0.05. |
| Fixed programs | The 12 contrasts and six original conditional associations matched their archived point estimates, intervals and within-family BH adjustments. The equal-sex PI63 contrast was −0.250707. |
| Cross-layer intersection | 8,753 uniquely evaluable genes. The broad lipid set contained 308 evaluable genes, including two dual decreases. |
| Candidate follow-up and mouse | The four candidate-to-PI slopes and the 12 wheel-access contrasts regenerated. The mouse intervals agreed with the separate linear-model and HC3 calculation. |
| Figure 2 | All four point estimates and eight HC3 interval limits matched the checked figure source within 1e−10 log₂ CPM. Both the PNG and the PDF regenerated. |
| Cell reference | The six original cell inputs were checked against cached deposited files. Reaggregation reproduced the three candidate cell reference tables byte for byte. |

Model and bibliography decisions are described in the manuscript. All cohort-level interpretations use the original multiple-testing families. The replay begins with count or abundance inputs rather than upstream quantification.
