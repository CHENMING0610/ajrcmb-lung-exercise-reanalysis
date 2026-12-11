#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript reds_phase_contrasts.R REBUILT_DIR OUTPUT_DIR")
d <- subset(read.delim(file.path(args[1L], "animal_values.tsv")), cohort == "REDs")
stopifnot(nrow(d) == 24L, identical(sort(unique(d$zt)), c("ZT05", "ZT17")))
d$Lung <- d$lung_log2cpm
d$Heart <- d$heart_log2cpm
d$Liver <- d$liver_log2cpm
d$Lung_minus_heart <- d$Lung - d$Heart
d$Lung_minus_liver <- d$Lung - d$Liver
d$Heart_minus_liver <- d$Heart - d$Liver
d$cell <- factor(paste(d$sex, d$zt, d$treated, sep = "|"))
stopifnot(all(table(d$cell) == 3L))
cells <- do.call(rbind, strsplit(levels(d$cell), "|", fixed = TRUE))
phase_weight <- (2 * as.numeric(cells[, 3L]) - 1) * ifelse(cells[, 2L] == "ZT17", 1, -1)
female <- phase_weight * (cells[, 1L] == "female")
male <- phase_weight * (cells[, 1L] == "male")
contrasts <- rbind(ZT17_minus_ZT05_female = female, ZT17_minus_ZT05_male = male,
                   ZT17_minus_ZT05_equal_sex = (female + male) / 2, sex_by_ZT = male - female)
endpoints <- c("Lung", "Heart", "Liver", "Lung_minus_heart", "Lung_minus_liver", "Heart_minus_liver")
results <- do.call(rbind, lapply(endpoints, function(endpoint) {
    f <- lm(reformulate("cell", response = endpoint, intercept = FALSE), d)
    b <- drop(contrasts %*% coef(f))
    cov <- sandwich::vcovHC(f, type = "HC3")
    se <- sqrt(diag(contrasts %*% cov %*% t(contrasts)))
    margin <- qt(0.975, df.residual(f)) * se
    data.frame(cohort = "REDs", scaling = "TMM", endpoint = endpoint, contrast = rownames(contrasts),
               n_model = nrow(d), n_in_contrast_strata = 3L * rowSums(contrasts != 0),
               df = df.residual(f), estimate = b, se = se, lower = b - margin, upper = b + margin,
               interval = "Pointwise 95% HC3 with residual t reference", row.names = NULL)
}))
old <- read.delim(file.path(args[1L], "submission_stats", "sex_and_phase_models.tsv"))
old <- old[old$cohort == "REDs" & old$scaling == "TMM" &
              old$contrast %in% c("ZT17_minus_ZT05", "sex_by_ZT"), ]
old$contrast[old$contrast == "ZT17_minus_ZT05"] <- "ZT17_minus_ZT05_equal_sex"
check <- merge(old, results, by = c("endpoint", "contrast"))
stopifnot(nrow(check) == 12L, max(abs(check$estimate.x - check$estimate.y)) < 1e-10,
          max(abs(check$se.x - check$se.y)) < 1e-10)
dir.create(args[2L], recursive = TRUE, showWarnings = FALSE)
write.table(results, file.path(args[2L], "reds_direct_phase_contrasts.tsv"),
            row.names = FALSE, sep = "\t", quote = FALSE)
