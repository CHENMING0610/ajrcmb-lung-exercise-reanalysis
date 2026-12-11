#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript arm_contrasts.R SUBMISSION_STATS_DIR OUTPUT_DIR")
dir.create(args[2L], showWarnings = FALSE, recursive = TRUE)

write_tsv <- function(tab, name) {
    write.table(tab, file.path(args[2L], name), row.names = FALSE, sep = "\t", quote = FALSE, na = "")
}

source <- read.delim(file.path(args[1L], "sex_and_phase_models.tsv"), stringsAsFactors = FALSE)
endpoints <- c("Lung", "Heart", "Liver", "Lung_minus_heart", "Lung_minus_liver", "Heart_minus_liver")
strata <- c("female", "male", "equal_sex")
source$arm_orientation <- ifelse(source$cohort == "MoTrPAC", "8w minus sedentary",
                                 "Deficient minus Control (higher minus lower work requirement)")
source$model <- ifelse(source$cohort == "MoTrPAC", "sex x arm (4 cells)", "sex x arm x phase (8 cells)")
source$interval <- "Pointwise 95% HC3 with residual t reference"
source$cell_n <- ifelse(source$cohort == "MoTrPAC", 5L, 3L)
source$n_in_contrast_strata <- source$n
single_sex <- source$contrast %in% c("female", "male")
single_sex_phase <- grepl("^(female|male)_ZT", source$contrast)
source$n_in_contrast_strata[single_sex] <- source$n[single_sex] / 2L
source$n_in_contrast_strata[single_sex_phase] <- source$n[single_sex_phase] / 4L
stratum_definition <- c(
    female = "Female arm contrast, equally averaged over phases in REDs",
    male = "Male arm contrast, equally averaged over phases in REDs",
    equal_sex = "Equal-sex arm contrast, equally averaged over phases in REDs",
    male_minus_female = "Male minus female arm contrast, equally averaged over phases in REDs",
    female_ZT05 = "Female arm contrast at ZT05", female_ZT17 = "Female arm contrast at ZT17",
    male_ZT05 = "Male arm contrast at ZT05", male_ZT17 = "Male arm contrast at ZT17",
    ZT17_minus_ZT05 = "ZT17 minus ZT05 arm contrast, equally averaged over sexes",
    sex_by_ZT = "(Male minus female) arm contrast at ZT17 minus the same contrast at ZT05"
)
source$weights <- unname(stratum_definition[source$contrast])
stopifnot(!anyNA(source$weights))
write_tsv(source, "study_models.tsv")

source <- subset(source, contrast %in% strata)
study_fields <- c("n", "n_in_contrast_strata", "df", "estimate", "se", "lower", "upper", "arm_orientation", "model")
keys <- c("scaling", "contrast", "endpoint")
within <- function(cohort_name) source[source$cohort == cohort_name, c(keys, study_fields)]
cross <- merge(within("MoTrPAC"), within("REDs"), by = keys, suffixes = c("_motrpac", "_reds"))
cross$estimate <- cross$estimate_reds - cross$estimate_motrpac
var_reds <- cross$se_reds^2
var_motrpac <- cross$se_motrpac^2
cross$se <- sqrt(var_reds + var_motrpac)
cross$df <- (var_reds + var_motrpac)^2 / (var_reds^2 / cross$df_reds + var_motrpac^2 / cross$df_motrpac)
margin <- qt(0.975, cross$df) * cross$se
cross$lower <- cross$estimate - margin
cross$upper <- cross$estimate + margin
cross$comparison <- "REDs minus MoTrPAC (descriptive arithmetic difference)"
cross$interval <- "Pointwise 95%; independent study variance sum; Satterthwaite t reference"
cross <- cross[order(match(cross$scaling, c("TMM", "upper_quartile", "CLR")),
                     match(cross$contrast, strata), match(cross$endpoint, endpoints)), ]
stopifnot(nrow(cross) == 54L, !anyNA(cross$lower))
point <- function(t, name) t$estimate[t$endpoint == name]
within_groups <- split(cross, list(cross$scaling, cross$contrast), drop = TRUE)
stopifnot(all(vapply(within_groups, function(t) {
    abs(point(t, "Lung_minus_liver") - point(t, "Lung_minus_heart") -
        point(t, "Heart_minus_liver")) < 1e-12
}, logical(1))))

write_tsv(cross, "cross_study.tsv")
main <- subset(cross, scaling == "TMM" & endpoint %in% endpoints[c(1, 4, 5, 6)])
write_tsv(main[c(keys, "estimate", "se", "df", "lower", "upper", "n_motrpac", "n_reds",
                       "n_in_contrast_strata_motrpac", "n_in_contrast_strata_reds")], "table_1.tsv")
