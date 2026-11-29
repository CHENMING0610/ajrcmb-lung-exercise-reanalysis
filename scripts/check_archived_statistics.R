#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
p <- file.path(args[1L], "workspace/project/ajrcmb_submission")
qpath <- file.path(args[1L], "workspace")
files <- c("analysis_primary/rna/results/primary_gene_results.csv.gz",
           "analysis_primary/protein/results/primary_protein_results.csv.gz",
           "analysis_followup/paired_protein/results/paired20_protein_results.csv.gz")
names(files) <- c("RNA20", "protein24", "protein20")
expected <- list(RNA20 = c(15893L, 15886L, 167L), protein24 = c(10344L, 10344L, 104L),
                 protein20 = c(10344L, 10344L, 60L))
for (layer in names(files)) {
    x <- read.csv(file.path(qpath, files[layer]))
    actual <- c(nrow(x), sum(is.finite(x$pvalue)), sum(x$padj_fixed_family < .05, na.rm = TRUE))
    stopifnot(identical(actual, expected[[layer]]),
              isTRUE(all.equal(p.adjust(x$pvalue, "BH", n = nrow(x)), x$padj_fixed_family, tolerance = 5e-12)))
    cat(layer, actual, "\n")
}
r <- file.path(p, "hypothesis_support/results")
scores <- read.delim(file.path(r, "animal_program_scores.tsv"), check.names = FALSE)
results <- read.delim(file.path(r, "program_group_effects.tsv"))
g <- factor(paste(scores$sex, scores$training, sep = "."), c("female.control", "female.8w", "male.control", "male.8w"))
stopifnot(!anyNA(g), length(unique(scores$pid)) == 20L, all(table(g) == 5L))
d <- cbind(female_training = c(-1,1,0,0), male_training = c(0,0,-1,1),
           equal_sex_average_training = c(-.5,.5,-.5,.5), male_minus_female_training_interaction = c(1,-1,-1,1))
pis <- numeric(nrow(results))
for (i in seq_len(nrow(results))) {
    row <- results[i, ]
    y <- scores[[paste0("primary_gene_z__", row$pathway_id)]]
    a <- split(y, g)
    c <- d[, row$contrast]
    est <- sum(c * vapply(a, mean, numeric(1)))
    se_hc3 <- sqrt(sum(c^2 * vapply(a, var, numeric(1)) / (as.numeric(table(g)) - 1)))
    ci <- est + c(-1, 1) * qt(.975, 16) * se_hc3
    pis[i] <- 2 * pt(-abs(est/se_hc3), 16)
    stopifnot(isTRUE(all.equal(c(est, se_hc3, ci), as.numeric(row[c("estimate","SE_HC3","CI95_low","CI95_high")]),
                              tolerance = 1e-11)))
}
stopifnot(isTRUE(all.equal(p.adjust(pis, "BH"), results$q_BH12_exploratory, tolerance = 1e-11)))
cond <- read.delim(file.path(r, "conditional_associations.tsv"))
qcol <- grep("^q_BH6", colnames(cond), value = TRUE)
pcol <- grep("^p_HC3", colnames(cond), value = TRUE)
stopifnot(length(qcol) == 1L, length(pcol) == 1L,
          isTRUE(all.equal(p.adjust(cond[[pcol]], "BH"), cond[[qcol]], tolerance = 1e-11)),
          all(cond[[qcol]] > .10))
inter <- read.delim(file.path(p, "intersection_colocalization/results/bulk_program_intersection_counts.tsv"))
dual <- inter[inter$category == "both_down", ]
stopifnot(identical(dual$genes, c(0L, 0L, 2L, 2L)),
          identical(dual$program_measured_denominator, c(57L, 18L, 308L, 233L)),
          all(dual$common_measured_background == 8753L))
cat("Program contrasts HC3/BH12, conditional BH6, and strict intersection verified.\n")
