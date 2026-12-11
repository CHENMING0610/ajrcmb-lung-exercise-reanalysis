#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript replay_lipid_context.R REPLAY_DIR OUTPUT_DIR")
replay <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
emit <- function(x, filename) {
    write.table(x, file.path(out, filename), sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}

# Reuse the frozen input checks, cohort linkage, filtering, normalization and HC3 model definitions.
original <- readLines(file.path(replay, "benchmark", "run_background.R"))
boundary <- grep("^results <- lapply\\(mappings", original)
stopifnot(length(boundary) == 1L)
loaded <- new.env()
loaded$commandArgs <- function(trailingOnly) c(
    replay, file.path(replay, "benchmark", "inputs", "historical_lipid308.tsv"),
    file.path(replay, "benchmark", "inputs", "ensembl_rat_mouse.tsv"), out)
eval(parse(text = original[seq_len(boundary - 1L)]), loaded)
mapping <- loaded$mappings[[1L]]
genes <- subset(mapping, status == "background")
stopifnot(nrow(mapping) == 308L, sum(!is.na(mapping$mouse_id)) == 254L, nrow(genes) == 218L)

gmt <- strsplit(readLines(file.path(replay, "pathway", "inputs", "reactome_v98_cholesterol.gmt")),
                "\t", fixed = TRUE)[[1L]]
stopifnot(gmt[1L] == "R-RNO-191273")
members <- unique(gmt[-(1:2)])
genes$cholesterol_score_member <- genes$gene_id %in% members
stopifnot(length(members) == 104L, sum(genes$cholesterol_score_member) == 15L,
          !any(genes$cholesterol_score_member & genes$gene_symbol %in% c("Fads1", "Cyp4b1")))

make_interval <- function(estimate, variance, df) {
    se <- sqrt(variance)
    width <- qt(.975, df) * se
    data.frame(estimate = estimate, se = se, df = df, lower = estimate - width, upper = estimate + width)
}
combine <- function(rat, mouse) {
    variance <- rat$variance + mouse$variance
    df <- variance^2 / (rat$variance^2 / rat$df + mouse$variance^2 / mouse$df)
    rbind(cbind(comparison = "MoTrPAC", n_motrpac = 20L, n_reds = NA_integer_,
                make_interval(rat$estimate, rat$variance, rat$df)),
          cbind(comparison = "REDs", n_motrpac = NA_integer_, n_reds = 24L,
                make_interval(mouse$estimate, mouse$variance, mouse$df)),
          cbind(comparison = "REDs_minus_MoTrPAC", n_motrpac = 20L, n_reds = 24L,
                make_interval(mouse$estimate - rat$estimate, variance, df)))
}
decorate <- function(x, specification, scale, endpoint) {
    cbind(reds_model = specification, scaling = scale, endpoint = endpoint, x)
}

score <- function(cohort, ids, scale, centered) {
    animals <- cohort$animal
    for (organ in loaded$organs) {
        z <- cohort$matrices[[organ]]$values[[scale]][ids, , drop = FALSE]
        animals[[organ]] <- colMeans(z[genes$cholesterol_score_member, , drop = FALSE])
        if (centered) {
            animals[[organ]] <- animals[[organ]] - colMeans(z[!genes$cholesterol_score_member, , drop = FALSE])
        }
    }
    animals
}
score_summary <- function(rat, mouse, specification, scale, centered) {
    stopifnot(identical(rat$endpoint, mouse$endpoint))
    inputs <- function(x, index) {
        list(estimate = x$estimate[index], variance = x$se[index]^2, df = x$df[index])
    }
    rows <- lapply(seq_len(nrow(rat)), function(i) {
        decorate(combine(inputs(rat, i), inputs(mouse, i)), specification, scale, rat$endpoint[i])
    })
    cbind(score = if (centered) "member_minus_nonmember" else "member_mean", do.call(rbind, rows))
}

models <- c("reds_saturated", "reds_main")
benchmark <- list()
pathway <- list()
for (scale in c("TMM", "UQ")) {
    fit_rat <- loaded$cohort_fit(loaded$rat, genes$gene_id, "rat_full", scale)
    for (specification in models) {
        fit_mouse <- loaded$cohort_fit(loaded$mouse, genes$mouse_id, specification, scale)
        benchmark[[length(benchmark) + 1L]] <- do.call(rbind, lapply(loaded$ranked_fields, function(endpoint) {
            result <- combine(fit_rat[[endpoint]], fit_mouse[[endpoint]])
            result <- cbind(genes[rep(seq_len(nrow(genes)), times = 3L),
                                  c("gene_id", "gene_symbol", "mouse_id", "cholesterol_score_member")], result)
            decorate(result, specification, scale, endpoint)
        }))
        for (centered in c(FALSE, TRUE)) {
            x <- score(loaded$rat, genes$gene_id, scale, centered)
            y <- score(loaded$mouse, genes$mouse_id, scale, centered)
            pathway[[length(pathway) + 1L]] <- score_summary(
                loaded$released$fit_endpoints(x, "rat_full"),
                loaded$released$fit_endpoints(y, specification), specification, scale, centered)
        }
    }
}
benchmark <- do.call(rbind, benchmark)
pathway <- do.call(rbind, pathway)
primary <- subset(benchmark, reds_model == "reds_saturated" & scaling == "TMM")
legacy <- subset(benchmark, reds_model == "reds_main" & scaling == "TMM")
stopifnot(identical(primary$comparison, legacy$comparison), identical(primary$gene_id, legacy$gene_id),
          identical(primary$endpoint, legacy$endpoint), all(abs(primary$estimate - legacy$estimate) < 1e-11))

saved <- read.delim(file.path(replay, "benchmark", "results", "all_gene_results.tsv"))
saved <- subset(saved, method == "Ensembl_116_one_to_one_high_confidence" & scaling == "TMM")
legacy_difference <- subset(legacy, comparison == "REDs_minus_MoTrPAC")
for (endpoint in loaded$ranked_fields) {
    result <- legacy_difference[legacy_difference$endpoint == endpoint, ]
    # Compare keyed rows because the frozen table is rank-sorted.
    reference <- saved[match(result$gene_id, saved$gene_id), ]
    stopifnot(nrow(result) == nrow(genes), all(abs(result$estimate - reference[[paste0("B_", endpoint)]]) < 1e-10),
              all(abs(result$lower - reference[[paste0("B_low95_", endpoint)]]) < 1e-10),
              all(abs(result$upper - reference[[paste0("B_high95_", endpoint)]]) < 1e-10))
}
accepted <- read.delim(file.path(replay, "results", "submission_stats", "sex_and_phase_models.tsv"))
accepted <- subset(accepted, scaling == "TMM" & contrast == "equal_sex" & endpoint %in% loaded$ranked_fields)
accepted$comparison <- accepted$cohort
observed <- merge(subset(primary, gene_symbol == "Fads1" & comparison != "REDs_minus_MoTrPAC"),
                  accepted, by = c("comparison", "endpoint"))
stopifnot(nrow(observed) == 12L, max(abs(observed$estimate.x - observed$estimate.y)) < 1e-10,
          max(abs(observed$se.x - observed$se.y)) < 1e-10)
saved_pathway <- read.delim(file.path(replay, "pathway", "results", "cholesterol_estimates.tsv"))
saved_pathway$comparison <- gsub(" ", "_", saved_pathway$study, fixed = TRUE)
saved_pathway$score <- gsub(" ", "_", saved_pathway$score_type, fixed = TRUE)
checked <- merge(subset(pathway, reds_model == "reds_main"), saved_pathway,
                 by.x = c("comparison", "score", "endpoint", "scaling"),
                 by.y = c("comparison", "score", "endpoint", "scale"))
stopifnot(nrow(checked) == 84L, max(abs(checked$estimate.x - checked$estimate.y)) < 1e-10,
          max(abs(checked$lower.x - checked$lower.y)) < 1e-10, max(abs(checked$upper.x - checked$upper.y)) < 1e-10)

switch <- subset(primary, endpoint == "Heart_minus_liver" & comparison == "REDs_minus_MoTrPAC")
switch$rank_abs <- rank(-abs(switch$estimate), ties.method = "min")
switch <- switch[order(switch$rank_abs), ]
key <- c("reds_model", "scaling", "comparison", "gene_id", "gene_symbol", "cholesterol_score_member")
paired <- merge(subset(benchmark, endpoint == "Lung_minus_heart" & scaling == "TMM"),
                subset(benchmark, endpoint == "Lung_minus_liver" & scaling == "TMM"),
                by = key, suffixes = c("_heart", "_liver"))
paired$opposite_point_estimate_signs <- paired$estimate_heart * paired$estimate_liver < 0
paired$both_intervals_exclude_zero <- (paired$lower_heart > 0 | paired$upper_heart < 0) &
                                      (paired$lower_liver > 0 | paired$upper_liver < 0)
groups <- c("reds_model", "comparison", "both_intervals_exclude_zero")
total <- aggregate(rep(1L, nrow(paired)), paired[groups], sum)
changed <- aggregate(paired$opposite_point_estimate_signs, paired[groups], sum)
summary <- merge(total, changed, by = groups, suffixes = c("_total", "_opposite"))
names(summary)[4:5] <- c("genes_total", "genes_with_opposite_point_estimates")
emit(benchmark, "benchmark_effects_all.tsv")
emit(subset(primary, gene_symbol %in% c("Fads1", "Cyp4b1")), "benchmark_candidate_effects.tsv")
emit(switch, "benchmark_reference_switch_ranks.tsv")
emit(summary, "benchmark_sign_precision_model_sensitivity.tsv")
emit(subset(paired, opposite_point_estimate_signs & both_intervals_exclude_zero), "benchmark_opposite_supported.tsv")
emit(pathway, "cholesterol_score_effects.tsv")
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
cat("PASS: shared candidate/background models and archived additive sensitivities agree with frozen results.\n")
