#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 4L) {
    stop("Usage: Rscript scripts/refit_figure_2.R FROZEN_DIR MOUSE_REPLAY SOURCE_TSV [REFERENCE_TSV]")
}
root <- normalizePath(args[1L], mustWork = TRUE)
mouse_dir <- normalizePath(args[2L], mustWork = TRUE)
library(edgeR)

genes <- c("Cyp4b1", "Fads1")
mapping <- read.delim(file.path(mouse_dir, "mouse_mapping_and_eligibility.tsv"))
candidates <- mapping[mapping$outcome %in% genes, ]
stopifnot(nrow(candidates) == length(genes), setequal(candidates$outcome, genes),
          all(candidates$mapping_status == "unique"), all(candidates$used),
          !anyDuplicated(candidates$rat_ensembl))
candidates <- candidates[match(genes, candidates$outcome), ]

rat_meta <- read.csv(file.path(root, "workspace/analysis_primary/rna/results/primary_sample_design.csv"),
                     colClasses = "character")
load(file.path(root, "workspace/matrix_qc/rna/inputs/TRNSCRPT_LUNG_RAW_COUNTS.rda"))
rat_raw <- TRNSCRPT_LUNG_RAW_COUNTS
stopifnot(nrow(rat_meta) == 20L, !anyDuplicated(rat_meta$pid), !anyDuplicated(rat_meta$viallabel),
          !anyDuplicated(rat_raw$feature_ID), all(rat_meta$viallabel %in% colnames(rat_raw)),
          all(candidates$rat_ensembl %in% rat_raw$feature_ID))
rat_counts <- as.matrix(rat_raw[, rat_meta$viallabel, drop = FALSE])
rownames(rat_counts) <- rat_raw$feature_ID
sex <- factor(rat_meta$sex, levels = c("female", "male"))
training <- factor(rat_meta$training, levels = c("control", "8w"))
stopifnot(identical(colnames(rat_counts), rat_meta$viallabel), !anyNA(sex), !anyNA(training),
          all(table(sex, training) == 5L), all(rat_counts >= 0), all(rat_counts == round(rat_counts)))

# Use the normalization rule from wheel_lung.R within the rat cohort.
dge <- DGEList(rat_counts)
eligible <- rowSums(cpm(dge) >= 1) >= 3L
dge$samples$norm.factors <- calcNormFactors(dge[eligible, , keep.lib.sizes = TRUE],
                                           method = "TMM")$samples$norm.factors
rat_expression <- cpm(dge, log = TRUE, prior.count = 0.5)
cells <- interaction(sex, training, drop = TRUE)
weights <- tapply(ifelse(training == "8w", 0.5, -0.5), cells, unique)
rat <- do.call(rbind, lapply(seq_along(genes), function(i) {
    y <- rat_expression[candidates$rat_ensembl[i], ]
    estimate <- sum(weights * tapply(y, cells, mean))
    # For one fitted mean per cell, the HC3 variance of a mean is s^2/(n-1).
    var_hc3 <- tapply(y, cells, var) / (table(cells) - 1L)
    margin <- qt(0.975, length(y) - nlevels(cells)) * sqrt(sum(weights^2 * var_hc3))
    data.frame(cohort = "rat", outcome = genes[i], estimate, low95 = estimate - margin,
               high95 = estimate + margin, n = length(y))
}))

# Reuse the equal-sex, equal-phase candidate contrasts refit by wheel_lung.R.
wheel <- read.delim(file.path(mouse_dir, "mouse_wheel_contrasts.tsv"))
wheel <- wheel[wheel$outcome %in% genes & wheel$contrast == "equal_sex_phase", ]
stopifnot(nrow(wheel) == length(genes), setequal(wheel$outcome, genes),
          all(wheel$libraries == 24L), all(wheel$df == 16L))
mouse <- data.frame(cohort = "mouse", outcome = wheel$outcome, estimate = wheel$estimate,
                    low95 = wheel$low95, high95 = wheel$high95, n = wheel$libraries)
results <- rbind(rat, mouse)
results <- results[order(match(results$cohort, c("rat", "mouse")), match(results$outcome, genes)), ]
fields <- c("estimate", "low95", "high95")
stopifnot(all(is.finite(as.matrix(results[, fields]))), all(results$low95 < results$estimate),
          all(results$estimate < results$high95))

if (length(args) == 4L) {
    reference <- read.delim(args[4L])
    identifiers <- c("cohort", "outcome", "n")
    stopifnot(identical(results[, identifiers], reference[, identifiers]))
    max_diff <- max(abs(as.matrix(results[, fields]) - as.matrix(reference[, fields])))
    stopifnot(max_diff < 1e-10)
    cat(sprintf("PASS Figure 2: four estimates and eight confidence limits (max abs diff %.3g)\n", max_diff))
}
write.table(results, args[3L], sep = "\t", row.names = FALSE, quote = FALSE)
