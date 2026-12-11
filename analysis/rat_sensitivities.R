#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript rat_sensitivities.R INPUT_DIR REBUILT_DIR OUTPUT_DIR")
inputs <- args[1L]
rebuilt <- args[2L]
dest <- args[3L]
dir.create(dest, showWarnings = FALSE, recursive = TRUE)

write_tsv <- function(tab, name) {
    write.table(tab, file.path(dest, name), row.names = FALSE, sep = "\t", quote = FALSE, na = "")
}
read_rebuilt <- function(name) read.delim(file.path(rebuilt, name), stringsAsFactors = FALSE)
animal <- subset(read_rebuilt("animal_values.tsv"), cohort == "MoTrPAC")
animal$sex <- factor(animal$sex, levels = c("female", "male"))
animal$block <- factor(paste(animal$sex, animal$collection_date, sep = "|"))
animal$female_arm <- animal$treated * (animal$sex == "female")
animal$male_arm <- animal$treated * (animal$sex == "male")
stopifnot(nrow(animal) == 20L, all(table(animal$sex, animal$treated) == 5L))

organs <- c("Lung", "Heart", "Liver")
endpoint_weights <- rbind(
    Lung = c(1, 0, 0),
    Heart = c(0, 1, 0),
    Liver = c(0, 0, 1),
    Lung_minus_heart = c(1, -1, 0),
    Lung_minus_liver = c(1, 0, -1),
    Heart_minus_liver = c(0, 1, -1)
)
colnames(endpoint_weights) <- organs
organs_matrix <- as.matrix(animal[paste0(tolower(organs), "_log2cpm")])
colnames(organs_matrix) <- organs
values <- organs_matrix %*% t(endpoint_weights)
rownames(values) <- animal$pid

estimate <- function(formula, data, outcome) {
    formula <- update(formula, outcome ~ .)
    data$outcome <- outcome
    fit <- lm(formula, data = data, na.action = na.fail)
    x <- model.matrix(fit)
    indexes <- match(c("female_arm", "male_arm"), colnames(x))
    stopifnot(!anyNA(indexes), fit$rank == ncol(x))
    vectors <- matrix(0, nrow = 4L, ncol = ncol(x), dimnames = list(
        c("female", "male", "equal_sex", "male_minus_female"), colnames(x)))
    vectors[, indexes] <- rbind(c(1, 0), c(0, 1), c(0.5, 0.5), c(-1, 1))
    hats <- hatvalues(fit)
    point <- drop(vectors %*% coef(fit))
    unit <- hats >= 1 - 1e-8
    influence <- if (any(unit)) matrix(NA_real_, nrow(vectors), nrow(x)) else
        sweep(vectors %*% qr.solve(x, diag(nrow(x))), 2, residuals(fit) / (1 - hats), "*")
    if (!any(unit)) {
        # Check the per-animal influence implementation against sandwich's full HC3 covariance.
        check <- vectors %*% sandwich::vcovHC(fit, type = "HC3") %*% t(vectors)
        stopifnot(max(abs(check - tcrossprod(influence))) < 1e-8)
    }
    list(contrast = rownames(vectors), estimate = point, influence = influence, n = nrow(x),
         df = df.residual(fit), rank = fit$rank, max_hat = max(hats), unit_leverage_n = sum(unit),
         hats = hats,
         condition_number = kappa(x, exact = TRUE))
}
row_estimates <- function(res, method, endpoint) {
    se <- sqrt(rowSums(res$influence^2))
    margin <- qt(0.975, res$df) * se
    data.frame(method = method, endpoint = endpoint, contrast = res$contrast, n = res$n,
               rank = res$rank, df = res$df, estimate = res$estimate, se = se,
               lower = res$estimate - margin, upper = res$estimate + margin,
               max_hat = res$max_hat, unit_leverage_n = res$unit_leverage_n,
               interval_status = if (res$unit_leverage_n > 0) "HC3 unavailable at unit leverage" else
                   "Pointwise 95% HC3 with residual t reference",
               row.names = NULL)
}
fit_all <- function(indices, formula, method, extra = NULL) {
    d <- if (is.null(extra)) animal else cbind(animal, extra)
    do.call(rbind, lapply(colnames(values), function(endpoint) {
        row_estimates(estimate(formula, d[indices, ], values[indices, endpoint]), method, endpoint)
    }))
}

base_formula <- ~ sex + female_arm + male_arm
date_formula <- ~ block + female_arm + male_arm
indices <- seq_len(nrow(animal))
shared <- which(animal$shared_date)
stopifnot(length(shared) == 11L, length(unique(animal$block[shared])) == 4L)
base <- fit_all(indices, base_formula, "all_20_no_date_adjustment")
blocked <- fit_all(shared, date_formula, "shared_date_fixed_effect")
full_date <- fit_all(indices, date_formula, "all_20_date_fixed_effect")
write_tsv(rbind(base, blocked, full_date), "date_sensitivity.tsv")

# Refit at fixed normalized per-animal values, dropping one matched triplet per analysis.
loo <- do.call(rbind, lapply(indices, function(i) {
    out <- fit_all(indices[-i], base_formula, "drop_one_rat_fixed_TMM_normalization")
    out$dropped_pid <- animal$pid[i]
    out
}))
write_tsv(loo, "leave_one_rat.tsv")
loo_summary <- do.call(rbind, lapply(split(loo, list(loo$endpoint, loo$contrast), drop = TRUE), function(x) {
    data.frame(endpoint = x$endpoint[1L], contrast = x$contrast[1L], fits = nrow(x),
               min_estimate = min(x$estimate), max_estimate = max(x$estimate),
               min_lower = min(x$lower), max_lower = max(x$lower),
               min_upper = min(x$upper), max_upper = max(x$upper),
               n_positive = sum(x$estimate > 0), n_negative = sum(x$estimate < 0),
               intervals_above_0 = sum(x$lower > 0), intervals_below_0 = sum(x$upper < 0))
}))
write_tsv(loo_summary, "leave_one_rat_summary.tsv")

meta_env <- new.env()
load(file.path(inputs, "motrpac", "TRNSCRPT_META.rda"), meta_env)
load(file.path(inputs, "motrpac", "PHENO.rda"), meta_env)
metadata <- meta_env$TRNSCRPT_META
phenotype <- meta_env$PHENO
library_map <- subset(read_rebuilt("library_map.tsv"), cohort == "MoTrPAC")
meta_rows <- match(library_map$sample_name, metadata$viallabel)
stopifnot(!anyNA(meta_rows), !anyDuplicated(library_map$sample_name),
          all(as.character(library_map$pid) == as.character(metadata$PID[meta_rows])))

qc_names <- c("RIN", "median_5_3_bias", "pct_globin", "pct_umi_dup")
qc_columns <- c("pid", "sex", "arm", "tissue", "sample_name", "collection_date",
                "extraction_plate", "library_batch", "sequencing_batch", "lane")
qc <- cbind(library_map[qc_columns], metadata[meta_rows, qc_names])
stopifnot(nrow(qc) == 60L, all(vapply(qc[qc_names], is.numeric, logical(1))), !anyNA(qc[qc_names]))
write_tsv(qc, "qc_libraries.tsv")
qc_long <- reshape(qc[c("pid", "sex", "arm", "tissue", qc_names)], direction = "long",
                   varying = qc_names, v.names = "value", timevar = "metric", times = qc_names)
qc_groups <- split(qc_long, list(qc_long$tissue, qc_long$sex, qc_long$arm, qc_long$metric), drop = TRUE)
qc_summary <- do.call(rbind, lapply(qc_groups, function(x) {
    data.frame(tissue = x$tissue[1L], sex = x$sex[1L], arm = x$arm[1L], metric = x$metric[1L],
               n = nrow(x), mean = mean(x$value), sd = sd(x$value),
               median = median(x$value), min = min(x$value), max = max(x$value))
}))
write_tsv(qc_summary, "qc_by_organ_sex_arm.tsv")

qc_by_organ <- setNames(lapply(organs, function(organ) {
    x <- qc[qc$tissue == organ, ]
    stopifnot(!anyDuplicated(x$pid), setequal(x$pid, animal$pid))
    x[match(animal$pid, x$pid), qc_names]
}), organs)
vifs <- function(data, formula) {
    x <- as.data.frame(model.matrix(formula, data = data)[, -1L, drop = FALSE])
    sapply(names(x), function(col) {
        r2 <- summary(lm(reformulate(setdiff(names(x), col), response = col), data = x))$r.squared
        1 / (1 - r2)
    })
}
qc_formula <- reformulate(c("sex", "female_arm", "male_arm", qc_names))
qc_fit <- function(extra, outcome) {
    colnames(extra) <- qc_names
    # Standardize for diagnostics only. Arm contrasts are invariant to this recoding.
    d <- cbind(animal, as.data.frame(scale(extra)))
    model <- estimate(qc_formula, d, outcome)
    model$vifs <- vifs(d, qc_formula)
    model
}
adjusted <- setNames(lapply(organs, function(organ) {
    qc_fit(qc_by_organ[[organ]], organs_matrix[, organ])
}), organs)
outcomes <- rownames(endpoint_weights)
qc_result <- do.call(rbind, lapply(outcomes, function(endpoint) {
    w <- endpoint_weights[endpoint, ]
    nonzero <- organs[w != 0]
    fits <- adjusted[nonzero]
    ref <- fits[[1L]]
    ref$estimate <- Reduce(`+`, Map(function(fit, weight) fit$estimate * weight, fits, w[nonzero]))
    # Combine per-animal scores before summing squares to retain within-animal covariance.
    ref$influence <- Reduce(`+`, Map(function(fit, weight) fit$influence * weight, fits, w[nonzero]))
    ref$max_hat <- max(vapply(fits, "[[", numeric(1), "max_hat"))
    ref$unit_leverage_n <- max(vapply(fits, "[[", numeric(1), "unit_leverage_n"))
    row_estimates(ref, "organ_specific_QC_adjustment", endpoint)
}))
paired <- outcomes[grepl("_minus_", outcomes)]
difference_fits <- setNames(lapply(paired, function(endpoint) {
    w <- endpoint_weights[endpoint, ]
    a <- organs[w == 1]
    b <- organs[w == -1]
    qc_fit(qc_by_organ[[a]] - qc_by_organ[[b]], values[, endpoint])
}), paired)
difference_adjustments <- do.call(rbind, lapply(paired, function(endpoint) {
    row_estimates(difference_fits[[endpoint]], "paired_QC_metric_differences", endpoint)
}))
write_tsv(rbind(base, qc_result, difference_adjustments), "qc_sensitivity.tsv")
qc_diagnostics <- c(adjusted, difference_fits)
write_tsv(do.call(rbind, lapply(names(qc_diagnostics), function(endpoint) {
    a <- qc_diagnostics[[endpoint]]
    data.frame(endpoint = endpoint, pid = animal$pid, sex = animal$sex, arm = animal$arm,
               leverage = unname(a$hats), unit_leverage = unname(a$hats) >= 1 - 1e-8)
})), "qc_animal_leverage.tsv")
write_tsv(do.call(rbind, lapply(names(qc_diagnostics), function(endpoint) {
    a <- qc_diagnostics[[endpoint]]
    data.frame(endpoint = endpoint, max_hat = a$max_hat, n = a$n, df = a$df,
               standardized_design_condition_number = a$condition_number,
               max_vif_including_design_terms = max(a$vifs),
               covariate = names(a$vifs), vif = unname(a$vifs), row.names = NULL)
})), "qc_covariate_diagnostics.tsv")

lung <- library_map[library_map$tissue == "Lung", ]
source_row <- match(lung$sample_name, phenotype$viallabel)
stopifnot(!anyNA(source_row), !anyDuplicated(lung$pid),
          all(as.character(lung$pid) == as.character(phenotype$pid[source_row])))
cage_fields <- c("key.protocol", "key.agegroup", "key.d_arrive", "key.anirandgroup", "key.siteid",
                 "registration.batchnumber", "registration.cagenumber")
cage <- cbind(lung[c("pid", "sex", "arm", "collection_date", "sample_name")], phenotype[source_row, cage_fields])
key_fields <- c("key.siteid", "key.d_arrive", "registration.batchnumber", "registration.cagenumber")
cage$registry_cage_key <- apply(cage[key_fields], 1L, paste, collapse = "|")
maps <- split(cage$pid, cage$registry_cage_key)
arm_maps <- split(cage$arm, cage$registry_cage_key)
cage$n_analysis_animals_for_registry_key <- lengths(maps)[cage$registry_cage_key]
cage$n_analysis_arms_for_registry_key <- vapply(arm_maps, function(x) length(unique(x)), integer(1))[cage$registry_cage_key]
cage$housing_scope <- "Registration record only; intervention cage assignment or duration cannot be established."
write_tsv(cage, "rat_cages.tsv")
write_tsv(data.frame(
    design_feature = c("analysis_animals", "analysis_libraries", "overlapping_collection_dates_between_sexes",
                       "shared_arm_collection_date_blocks", "animals_in_shared_blocks",
                       "all_20_date_model_unit_leverage", "registration_cage_keys",
                       "registration_keys_with_two_analysis_animals",
                       "registration_keys_crossing_analysis_arms"),
    count = c(nrow(animal), nrow(qc), length(intersect(
                   animal$collection_date[animal$sex == "female"], animal$collection_date[animal$sex == "male"])),
              length(unique(animal$block[shared])), length(shared), full_date$unit_leverage_n[1L],
              length(maps), sum(lengths(maps) > 1L),
              sum(vapply(arm_maps, function(x) length(unique(x)) > 1L, logical(1)))),
    source_scope = c(rep("Frozen library and animal maps", 6L), rep("PHENO registration metadata", 3L))
), "design_audit.tsv")
