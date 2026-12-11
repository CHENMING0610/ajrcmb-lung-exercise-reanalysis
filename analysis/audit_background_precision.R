#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript audit_background_precision.R REPLAY_DIR OUTPUT_DIR")
replay <- normalizePath(args[1L], mustWork = TRUE)
dest <- args[2L]
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
original <- readLines(file.path(replay, "benchmark", "run_background.R"))
boundary <- grep("^results <- lapply\\(mappings", original)
stopifnot(length(boundary) == 1L)
run <- new.env()
run$commandArgs <- function(trailingOnly) {
    c(replay, file.path(replay, "benchmark", "inputs", "historical_lipid308.tsv"),
      file.path(replay, "benchmark", "inputs", "ensembl_rat_mouse.tsv"), dest)
}
eval(parse(text = original[seq_len(boundary - 1L)]), run)
genes <- subset(run$mappings[[1L]], status == "background")
stopifnot(nrow(genes) == 218L)
fit_rat <- run$cohort_fit(run$rat, genes$gene_id, "rat_full", "TMM")
fit_mouse <- run$cohort_fit(run$mouse, genes$mouse_id, "reds_main", "TMM")
archived <- read.delim(file.path(replay, "benchmark", "results", "all_gene_results.tsv"))
archived <- subset(archived, method == "Ensembl_116_one_to_one_high_confidence" & scaling == "TMM")
archived <- archived[match(genes$gene_id, archived$gene_id), ]

summarize_one <- function(a, b, endpoint) {
    width_a <- qt(0.975, a$df) * sqrt(a$variance)
    width_b <- qt(0.975, b$df) * sqrt(b$variance)
    intervals <- list(
        MoTrPAC = data.frame(estimate = a$estimate, lower = a$estimate - width_a, upper = a$estimate + width_a),
        REDs = data.frame(estimate = b$estimate, lower = b$estimate - width_b, upper = b$estimate + width_b))
    d <- b$estimate - a$estimate
    v <- a$variance + b$variance
    df <- v^2 / (a$variance^2 / a$df + b$variance^2 / b$df)
    width_d <- qt(0.975, df) * sqrt(v)
    intervals$REDs_minus_MoTrPAC <- data.frame(estimate = d, lower = d - width_d, upper = d + width_d)
    stopifnot(all(abs(d - archived[[paste0("B_", endpoint)]]) < 1e-10),
        all(abs(d - width_d - archived[[paste0("B_low95_", endpoint)]]) < 1e-10),
        all(abs(d + width_d - archived[[paste0("B_high95_", endpoint)]]) < 1e-10))
    intervals
}
lh <- summarize_one(fit_rat$Lung_minus_heart, fit_mouse$Lung_minus_heart, "Lung_minus_heart")
ll <- summarize_one(fit_rat$Lung_minus_liver, fit_mouse$Lung_minus_liver, "Lung_minus_liver")
excludes_zero <- function(x) x$lower > 0 | x$upper < 0
detail <- lapply(names(lh), function(type) {
    a <- lh[[type]]
    b <- ll[[type]]
    data.frame(comparison = type, gene_id = genes$gene_id, gene_symbol = genes$gene_symbol,
        heart_referenced_estimate = a$estimate, heart_lower = a$lower, heart_upper = a$upper,
        liver_referenced_estimate = b$estimate, liver_lower = b$lower, liver_upper = b$upper,
        number_of_intervals_excluding_zero = as.integer(excludes_zero(a)) + as.integer(excludes_zero(b)),
        opposite_point_estimate_signs = a$estimate * b$estimate < 0)
})
tab <- do.call(rbind, detail)
count <- aggregate(gene_id ~ comparison + number_of_intervals_excluding_zero + opposite_point_estimate_signs,
                   tab, length)
names(count)[ncol(count)] <- "genes"
counts <- expand.grid(comparison = names(lh), number_of_intervals_excluding_zero = 0:2,
                      opposite_point_estimate_signs = c(FALSE, TRUE))
counts <- merge(counts, count, all.x = TRUE, sort = FALSE)
counts$genes[is.na(counts$genes)] <- 0
stopifnot(all(tapply(counts$genes, counts$comparison, sum) == 218))
write.table(tab, file.path(dest, "benchmark_sign_precision_all_genes.tsv"),
            row.names = FALSE, quote = FALSE, sep = "\t")
write.table(counts, file.path(dest, "benchmark_sign_precision_counts.tsv"),
            row.names = FALSE, quote = FALSE, sep = "\t")
