#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
root <- normalizePath(args[1L])
out <- normalizePath(args[2L])
mode <- match.arg(args[3L], c("primary", "with-cages"))
suppressPackageStartupMessages(library(DESeq2))

ws <- file.path(root, "data/frozen/workspace")
read_csv <- function(path, ...) read.csv(file.path(ws, path), check.names = FALSE, ...)
env <- new.env()
load(file.path(ws, "matrix_qc/rna/inputs/TRNSCRPT_LUNG_RAW_COUNTS.rda"), envir = env)
raw <- env$TRNSCRPT_LUNG_RAW_COUNTS
meta <- read_csv("design_audit/motrpac/primary_rna_sample_design.csv", colClasses = "character")
eligible <- readLines(file.path(ws, "matrix_qc/rna/outputs/eligible_gene_ids.txt"))
target <- match(eligible, raw$feature_ID)
stopifnot(length(eligible) == 15893L, !anyDuplicated(eligible), !anyNA(target),
          !anyDuplicated(meta$pid), all(table(meta$sex, meta$group) == 5L))
counts <- as.matrix(raw[target, meta$viallabel])
rownames(counts) <- eligible
stopifnot(all(is.finite(counts)), all(counts >= 0), all(counts == trunc(counts)))
storage.mode(counts) <- "integer"
meta$sex <- factor(meta$sex, c("female", "male"))
meta$training <- factor(meta$group, c("control", "8w"))
rownames(meta) <- meta$viallabel

fit <- function(name, samples) {
    col_data <- meta[samples, ]
    model <- DESeqDataSetFromMatrix(counts[, samples], col_data, design = ~ sex + training)
    model <- DESeq(model, test = "Wald", fitType = "parametric", sfType = "ratio",
                   betaPrior = FALSE, minReplicatesForReplace = Inf, useT = FALSE, quiet = TRUE)
    cutoff <- qf(.99, 3, nrow(col_data) - 3L)
    stats <- as.data.frame(results(model, contrast = c("training", "8w", "control"),
                                   independentFiltering = FALSE, cooksCutoff = cutoff))
    converged <- mcols(model)$betaConv
    flagged <- mcols(model)$maxCooks > cutoff
    tested <- is.finite(stats$pvalue) & is.finite(stats$stat) &
        is.finite(stats$log2FoldChange) & is.finite(stats$lfcSE) &
        !is.na(converged) & converged & (is.na(flagged) | !flagged)
    stats$pvalue[!tested] <- NA_real_
    res <- data.frame(gene_id = eligible, log2FoldChange = stats$log2FoldChange,
                      CI95_low = stats$log2FoldChange - qnorm(.975) * stats$lfcSE,
                      CI95_high = stats$log2FoldChange + qnorm(.975) * stats$lfcSE,
                      pvalue = stats$pvalue, statistic = stats$stat, tested = tested,
                      padj_fixed_family = p.adjust(stats$pvalue, "BH", n = length(eligible)))
    if (name == "primary") {
        archive <- read_csv("analysis_primary/rna/results/primary_gene_results.csv.gz")
        stopifnot(identical(archive$gene_id, res$gene_id),
                  identical(is.finite(archive$pvalue), unname(tested)),
                  sum(tested) == 15886L,
                  sum(res$padj_fixed_family < .05, na.rm = TRUE) == 167L,
                  isTRUE(all.equal(archive$padj_fixed_family, res$padj_fixed_family, tolerance = 1e-5)),
                  max(abs(archive$log2FoldChange[tested] - res$log2FoldChange[tested])) < 1e-4)
        frozen_sf <- read_csv("analysis_primary/rna/results/primary_sample_design.csv")
        stopifnot(max(abs(sizeFactors(model) - frozen_sf$size_factor[match(samples, frozen_sf$viallabel)])) < 1e-9)
    }
    write.table(res, file.path(out, paste0(name, "_rna.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
    cat(name, "RNA tests", sum(tested), "q < .05", sum(res$padj_fixed_family < .05, na.rm = TRUE), "\n")
    res
}

invisible(fit("primary", meta$viallabel))
if (mode == "with-cages") {
    subsets <- read_csv("matrix_qc/rna/outputs/registration_cage_sensitivity_manifests.csv",
                        colClasses = "character")
    expect <- read.delim(file.path(root, "data/inputs/rat_rna_cage_expected.tsv"))
    for (name in unique(subsets$subset_id)) {
        selected <- subsets[subsets$subset_id == name, ]
        stopifnot(nrow(selected) == 17L, !anyDuplicated(selected$registration_cage_key))
        refit <- fit(name, selected$viallabel)
        prior <- expect[expect$analysis == name, ]
        chosen <- refit$log2FoldChange[match(prior$gene_id, refit$gene_id)]
        stopifnot(nrow(prior) == 2L, all(chosen < 0), max(abs(prior$estimate - chosen)) < 1e-6)
    }
}
writeLines(capture.output(sessionInfo()), file.path(out, "rna_session.txt"))
