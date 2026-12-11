#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript analysis/verify_public_counts.R DATA_DIR")
if (!requireNamespace("sandwich", quietly = TRUE)) stop("Install R package sandwich")
dir <- normalizePath(args[1L], mustWork = TRUE)
read_table <- function(name) read.delim(file.path(dir, name), na.strings = "", check.names = FALSE)
assert_close <- function(actual, expected) {
    stopifnot(length(actual) == length(expected), all(is.finite(actual)), all(is.finite(expected)),
              all(abs(actual - expected) < 1e-10))
}

models <- read_table("model_results.tsv")
difference <- read_table("between_cohort.tsv")
leave_out <- read_table("leave_one_out.tsv")
animals <- read_table("animal_values.tsv")
libraries <- read_table("library_map.tsv")

stopifnot(nrow(models) == 42L, nrow(difference) == 28L, nrow(leave_out) == 308L,
          nrow(animals) == 44L, nrow(libraries) == 132L,
          !anyDuplicated(animals[c("cohort", "pid")]),
          !anyDuplicated(libraries[c("cohort", "pid", "tissue")]))

data_for_variant <- function(co, variant) {
    x <- subset(animals, cohort == co)
    if (variant == "Shared dates") x <- subset(x, shared_date)
    for (organ in c("Lung", "Heart", "Liver")) {
        samples <- subset(libraries, cohort == co & tissue == organ)
        index <- match(x$pid, samples$pid)
        stopifnot(!anyNA(index))
        assert_close(samples$raw_count[index], x[[paste0(tolower(organ), "_raw_count")]])
        assert_close(samples$tmm_log2cpm[index], x[[paste0(tolower(organ), "_log2cpm")]])
        x[[organ]] <- samples[[if (variant == "Upper quartile") "uq_log2cpm" else "tmm_log2cpm"]][index]
    }
    x$Lung_minus_heart <- x$Lung - x$Heart
    x$Lung_minus_liver <- x$Lung - x$Liver
    x$Heart_minus_liver <- x$Heart - x$Liver
    x$Lung_minus_comparators <- (x$Lung_minus_heart + x$Lung_minus_liver) / 2
    x
}

refit <- function(x, co, variant, endpoint) {
    x$y <- x[[endpoint]]
    if (co == "MoTrPAC") {
        if (variant == "Shared dates") {
            x$date <- interaction(x$sex, x$collection_date, drop = TRUE)
            fit <- lm(y ~ 0 + date + sex:treated, data = x)
            w <- c(rep(0, nlevels(x$date)), 0.5, 0.5)
        } else {
            x$condition <- interaction(x$sex, x$treated)
            fit <- lm(y ~ 0 + condition, data = x)
            w <- rep(c(-0.5, 0.5), each = 2L)
        }
    } else if (variant == "REDs saturated") {
        x$condition <- interaction(x$sex, x$zt, x$treated)
        fit <- lm(y ~ 0 + condition, data = x)
        w <- rep(c(-0.25, 0.25), each = 4L)
    } else {
        fit <- lm(y ~ treated + sex + zt, data = x)
        w <- c(0, 1, 0, 0)
    }
    se <- sqrt(drop(t(w) %*% sandwich::vcovHC(fit, type = "HC3") %*% w))
    delta <- sum(coef(fit) * w)
    df <- df.residual(fit)
    c(estimate = delta, lower = delta - qt(0.975, df) * se,
      upper = delta + qt(0.975, df) * se, se = se, df = df, n = nrow(x))
}

fields <- c("estimate", "lower", "upper", "se", "df", "n")
for (i in seq_len(nrow(models))) {
    row <- models[i, ]
    x <- data_for_variant(row$cohort, row$variant)
    assert_close(unlist(row[fields]), refit(x, row$cohort, row$variant, row$endpoint))
}
for (co in unique(leave_out$cohort)) {
    x <- data_for_variant(co, "Main")
    rows <- subset(leave_out, cohort == co)
    for (i in seq_len(nrow(rows))) {
        row <- rows[i, ]
        fields <- c("estimate", "lower", "upper", "n")
        alternate <- refit(subset(x, pid != row$omitted_pid), co, "Main", row$endpoint)
        assert_close(unlist(row[fields]), alternate[fields])
    }
}
for (i in seq_len(nrow(difference))) {
    row <- difference[i, ]
    rat_spec <- switch(row$variant, "MoTrPAC shared dates" = "Shared dates",
                       "Upper quartile" = "Upper quartile", "Main")
    mouse_spec <- switch(row$variant, "REDs saturated" = "REDs saturated",
                         "Upper quartile" = "Upper quartile", "Main")
    fetch <- function(co, spec) subset(models, cohort == co & variant == spec & endpoint == row$endpoint)
    rat <- fetch("MoTrPAC", rat_spec)
    mouse <- fetch("REDs", mouse_spec)
    variance <- c(rat$se^2, mouse$se^2)
    se <- sqrt(sum(variance))
    df <- sum(variance)^2 / sum(variance^2 / c(rat$df, mouse$df))
    estimate <- mouse$estimate - rat$estimate
    assert_close(unlist(row[c("estimate", "lower", "upper", "se", "df")]),
                 c(estimate, estimate - qt(0.975, df) * se, estimate + qt(0.975, df) * se, se, df))
}

cat("PASS: independent lm and sandwich HC3 reproduced 42 models and 308 leave-one-out rows.\n")
cat("PASS: reproduced 28 independent variance-sum contrasts and matched 132 library records to 44 animals.\n")
