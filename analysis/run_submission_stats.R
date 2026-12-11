#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript run_submission_stats.R REPLAY_DIR OUTPUT_DIR")
replay <- normalizePath(args[1L], mustWork = TRUE)
dest <- args[2L]
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
emit <- function(data, name) {
    write.table(data, file.path(dest, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}

# Replay data loading, source hashes, animal matching, and original log-CPM implementation.
source_lines <- readLines(file.path(replay, "analysis", "fit_public_counts.R"))
entry <- match("rat <- prepare_cohort(read_motrpac())", source_lines)
stopifnot(!is.na(entry))
released <- new.env()
released$commandArgs <- function(trailingOnly) c(file.path(replay, "inputs"), dest)
eval(parse(text = source_lines[seq_len(entry - 1L)]), envir = released)
rat <- released$read_motrpac()
mouse <- released$read_reds()
rat_prepared <- released$prepare_cohort(rat)
mouse_prepared <- released$prepare_cohort(mouse)
organs <- released$tissue_names

responses <- function(data, among = organs) {
    out <- data[among]
    out$Lung_minus_heart <- out$Lung - out$Heart
    out$Lung_minus_liver <- out$Lung - out$Liver
    out$Heart_minus_liver <- out$Heart - out$Liver
    out
}

model_contrasts <- function(data, specification) {
    phase <- if (specification == "REDs") data$zt else rep("all", nrow(data))
    cell <- factor(paste(data$sex, data$treated, phase, sep = "|"))
    x <- model.matrix(~ 0 + cell)
    cells <- do.call(rbind, strsplit(levels(cell), "|", fixed = TRUE))
    weighting <- function(sex, phases = unique(phase)) {
        in_strata <- cells[, 1] == sex & cells[, 3] %in% phases
        n_phases <- length(phases)
        (2 * as.numeric(cells[, 2]) - 1) * in_strata / n_phases
    }
    female <- weighting("female")
    male <- weighting("male")
    w <- rbind(female = female, male = male, equal_sex = (female + male) / 2,
               male_minus_female = male - female)
    if (specification == "REDs") {
        w <- rbind(w,
            female_ZT05 = weighting("female", "ZT05"), female_ZT17 = weighting("female", "ZT17"),
            male_ZT05 = weighting("male", "ZT05"), male_ZT17 = weighting("male", "ZT17"),
            ZT17_minus_ZT05 = (weighting("female", "ZT17") + weighting("male", "ZT17") -
                weighting("female", "ZT05") - weighting("male", "ZT05")) / 2,
            sex_by_ZT = (weighting("male", "ZT17") - weighting("female", "ZT17")) -
                (weighting("male", "ZT05") - weighting("female", "ZT05")))
    }
    list(x = x, w = w)
}

fit_contrasts <- function(data, cohort, scaling, model = model_contrasts(data, cohort)) {
    x <- model$x
    weights <- model$w
    stopifnot(qr(x)$rank == ncol(x))
    inverse <- solve(crossprod(x))
    projection <- inverse %*% t(x)
    hat <- rowSums((x %*% inverse) * x)
    stopifnot(all(hat < 1 - 1e-8))
    df <- nrow(x) - ncol(x)
    y <- as.matrix(responses(data))
    estimates <- weights %*% projection %*% y
    residuals <- y - x %*% projection %*% y
    score_weights <- sweep(weights %*% projection, 2L, 1 - hat, "/")
    se <- sqrt(score_weights^2 %*% residuals^2)
    margin <- qt(0.975, df) * se
    rows <- expand.grid(contrast = rownames(weights), endpoint = colnames(y))
    rows <- transform(rows, cohort = cohort, scaling = scaling, n = nrow(x), df = df,
        estimate = c(estimates), se = c(se), lower = c(estimates - margin), upper = c(estimates + margin),
        descriptive_t = c(estimates / se),
        nominal_p = c(2 * pt(-abs(estimates / se), df)))
    stopifnot(all(abs(estimates[, "Lung_minus_liver"] - estimates[, "Lung_minus_heart"] -
                      estimates[, "Heart_minus_liver"]) < 1e-12))
    diagnostics <- data.frame(cohort = cohort, scaling = scaling, pid = data$pid, sex = data$sex,
        arm = data$arm, date = data$collection_date, zt = data$zt, leverage = hat,
        heart_minus_liver_residual = residuals[, "Heart_minus_liver"],
        heart_minus_liver_fitted = y[, "Heart_minus_liver"] - residuals[, "Heart_minus_liver"])
    list(results = rows, diagnostics = diagnostics)
}

# Alternate denominator: the geometric mean of the same detected genes in all three tissues
# within a cohort. It does not calibrate absolute RNA abundance or cross-study batches.
clr_data <- function(source, data) {
    ids <- lapply(organs, function(organ) rownames(source$matrices[[organ]]))
    common <- Reduce(intersect, ids)
    matrices <- setNames(lapply(organs, function(organ) {
        records <- source$map[source$map$tissue == organ, ]
        records <- records[match(data$pid, records$pid), ]
        counts <- as.matrix(source$matrices[[organ]][, records$sample_name, drop = FALSE])
        stopifnot(!anyDuplicated(rownames(counts)), identical(as.character(records$pid), as.character(data$pid)))
        counts
    }), organs)
    all_detected <- lapply(matrices, function(x) {
        raw_cpm <- sweep(x, 2, colSums(x), "/") * 1e6
        rownames(x)[rowSums(raw_cpm >= 1) >= 3L]
    })
    denominator_ids <- sort(Reduce(intersect, c(list(common), all_detected)))
    # Exclude version-stripped duplicates from the mouse release in both the reference set and count matrices.
    mouse_or_rat_ids <- sub("\\.[0-9]+$", "", ids[[1L]])
    ambiguous <- unique(mouse_or_rat_ids[duplicated(mouse_or_rat_ids)])
    denominator_ids <- denominator_ids[!sub("\\.[0-9]+$", "", denominator_ids) %in% ambiguous]
    stopifnot(source$target %in% denominator_ids)
    for (organ in organs) {
        x <- log2(matrices[[organ]][denominator_ids, , drop = FALSE] + 0.5)
        data[[organ]] <- as.numeric(x[source$target, ] - colMeans(x))
    }
    list(values = data, reference_ids = denominator_ids)
}
rat_clr <- clr_data(rat, rat_prepared$tmm)
mouse_clr <- clr_data(mouse, mouse_prepared$tmm)
emit(rbind(data.frame(cohort = "MoTrPAC", gene_id = rat_clr$reference_ids),
           data.frame(cohort = "REDs", gene_id = mouse_clr$reference_ids)), "clr_reference_genes.tsv")
fits <- list(
    fit_contrasts(rat_prepared$tmm, "MoTrPAC", "TMM"),
    fit_contrasts(mouse_prepared$tmm, "REDs", "TMM"),
    fit_contrasts(rat_prepared$uq, "MoTrPAC", "upper_quartile"),
    fit_contrasts(mouse_prepared$uq, "REDs", "upper_quartile"),
    fit_contrasts(rat_clr$values, "MoTrPAC", "CLR"),
    fit_contrasts(mouse_clr$values, "REDs", "CLR"))
models <- do.call(rbind, lapply(fits, "[[", "results"))
emit(models, "sex_and_phase_models.tsv")
emit(do.call(rbind, lapply(fits, "[[", "diagnostics")), "fit_diagnostics.tsv")

summarize_discrepancy <- function(models) {
    keys <- c("contrast", "endpoint", "scaling")
    selected <- subset(models, contrast %in% c("female", "male", "equal_sex"))
    a <- subset(selected, cohort == "MoTrPAC")
    b <- subset(selected, cohort == "REDs")
    combined <- merge(a, b, by = keys, suffixes = c("_rat", "_mouse"), sort = FALSE)
    combined$descriptive_discrepancy <- combined$estimate_mouse - combined$estimate_rat
    keep <- c(keys, "estimate_rat", "lower_rat", "upper_rat", "estimate_mouse", "lower_mouse", "upper_mouse",
              "descriptive_discrepancy")
    combined[keep]
}
descriptive <- summarize_discrepancy(models)
emit(descriptive, "same_sex_descriptive_discrepancies.tsv")

# Verify equivalence of the original and the reconstructed equal-sex point estimates.
legacy <- read.delim(file.path(replay, "results", "model_results.tsv"))
tmm <- subset(models, scaling == "TMM" & contrast == "equal_sex")
orig <- merge(tmm, subset(legacy, variant == "Main"), by = c("cohort", "endpoint"))
stopifnot(nrow(orig) == 12L, all(abs(orig$estimate.x - orig$estimate.y) < 1e-10))
rat_orig <- subset(orig, cohort == "MoTrPAC")
mouse_sat <- merge(subset(tmm, cohort == "REDs"), subset(legacy, variant == "REDs saturated"),
                   by = c("cohort", "endpoint"))
stopifnot(nrow(mouse_sat) == 6L,
    all(abs(rat_orig$lower.x - rat_orig$lower.y) < 1e-10),
    all(abs(rat_orig$upper.x - rat_orig$upper.y) < 1e-10),
    all(abs(mouse_sat$lower.x - mouse_sat$lower.y) < 1e-10),
    all(abs(mouse_sat$upper.x - mouse_sat$upper.y) < 1e-10))

rat_map <- rat_prepared$map
rat_map$shared_date <- rat_prepared$tmm$shared_date[match(rat_map$pid, rat_prepared$tmm$pid)]
fields <- c("tissue", "extraction_plate", "library_batch", "sequencing_batch", "lane", "sex", "arm")
batch <- aggregate(rep(1, nrow(rat_map)), rat_map[fields], sum)
names(batch)[ncol(batch)] <- "libraries"
emit(batch, "motrpac_batch_by_tissue_sex_arm.tsv")
fields <- c("sex", "arm", "collection_date", "shared_date")
roster <- subset(rat_map, tissue == "Lung")
stopifnot(nrow(roster) == 20L, sum(roster$shared_date) == 11L)
date <- aggregate(rep(1, nrow(roster)), roster[fields], sum)
names(date)[ncol(date)] <- "animals"
emit(date, "motrpac_calendar_support.tsv")
emit(rat_map, "motrpac_sample_diagnostic_map.tsv")

shared <- subset(rat_prepared$tmm, shared_date)
block_design <- released$model_matrix(shared, "rat_shared")
block_rank <- qr(block_design$design)$rank
block_hat <- rowSums((block_design$design %*% solve(crossprod(block_design$design))) *
                     block_design$design)
emit(data.frame(pid = shared$pid, sex = shared$sex, arm = shared$arm,
    date = shared$collection_date, leverage = block_hat, rank = block_rank,
    residual_df = nrow(shared) - block_rank), "shared_date_model_diagnostics.tsv")

# A date fixed-effect sensitivity on every animal has unit-leverage rows.
# List them rather than calculate HC3 intervals where 1 - leverage vanishes.
full_date <- released$model_matrix(rat_prepared$tmm, "rat_shared")
x_date <- full_date$design
x_inverse <- solve(crossprod(x_date))
full_date_h <- rowSums((x_date %*% x_inverse) * x_date)
emit(data.frame(pid = rat_prepared$tmm$pid, sex = rat_prepared$tmm$sex,
    arm = rat_prepared$tmm$arm, date = rat_prepared$tmm$collection_date,
    shared_date = rat_prepared$tmm$shared_date, leverage = full_date_h,
    unit_leverage = full_date_h >= 1 - 1e-8,
    rank = qr(x_date)$rank, residual_df = nrow(x_date) - qr(x_date)$rank),
    "full_date_model_diagnostics.tsv")
writeLines(capture.output(sessionInfo()), file.path(dest, "session_info.txt"))
