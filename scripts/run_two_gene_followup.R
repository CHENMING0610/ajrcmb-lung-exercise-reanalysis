#!/usr/bin/env Rscript
# Usage: Rscript run_two_gene_followup.R /path/to/AJRCMB_Complete_Handoff output_directory
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
workspace <- file.path(normalizePath(args[1]), "workspace")
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
hs <- "project/ajrcmb_submission/hypothesis_support"
rna <- "analysis_primary/rna/results"
protein24 <- "analysis_primary/protein/results"
protein20 <- "analysis_followup/paired_protein/results"
genes <- c(Cyp4b1 = "ENSRNOG00000055078", Fads1 = "ENSRNOG00000020480")
features <- c(Cyp4b1 = "NP_058695.2", Fads1 = "NP_445897.2")
pi_id <- "R-RNO-1483255"
read_tsv <- function(...) read.delim(file.path(workspace, ...), check.names = FALSE, stringsAsFactors = FALSE)
read_csv <- function(...) read.csv(file.path(workspace, ...), check.names = FALSE, stringsAsFactors = FALSE)
save_tsv <- function(x, file) {
    write.table(x, file.path(out, file), quote = FALSE, sep = "\t", row.names = FALSE, na = "")
}
agree <- function(a, b, tolerance = 1e-10) {
    isTRUE(all.equal(unname(a), unname(b), tolerance = tolerance, check.attributes = FALSE))
}
unique_match <- function(keys, source_keys) {
    ids <- match(keys, source_keys)
    stopifnot(!anyDuplicated(keys), !anyDuplicated(source_keys), !anyNA(ids))
    ids
}

cross <- read_tsv(hs, "input_audit/derived/RNA20_protein20_PID_crosswalk.tsv")
p20design <- read_csv(protein20, "paired20_model_design.csv")
p24design <- read_csv(protein24, "primary_model_design.csv")
rdesign <- read_csv(rna, "primary_sample_design.csv")
p20design <- p20design[unique_match(cross$pid, p20design$pid), ]
rdesign <- rdesign[unique_match(cross$pid, rdesign$pid), ]
p24_matched <- p24design[unique_match(cross$pid, p24design$pid), ]
stopifnot(
    nrow(cross) == 20L, nrow(p24design) == 24L, nrow(rdesign) == 20L, nrow(p20design) == 20L,
    all(cross$sex == rdesign$sex & cross$sex == p20design$sex & cross$sex == p24_matched$sex),
    all(cross$training == rdesign$training & cross$training == p20design$training & cross$training == p24_matched$training),
    all(cross$tmt_plex == p20design$tmt_plex & cross$tmt_plex == p24_matched$tmt_plex),
    all(cross$rna_viallabel == rdesign$viallabel & cross$rna_viallabel == p20design$RNA_viallabel),
    all(cross$protein_viallabel == p20design$protein_viallabel & cross$protein_viallabel == p24_matched$viallabel)
)
rsource <- read_csv(rna, "primary_normalized_counts.csv.gz")
p20source <- read_csv(hs, "input_audit/derived/paired20_measurements_from_primary24.csv.gz")
p24source <- read_csv("matrix_qc/protein/results/primary24_measurements.csv.gz")
stopifnot(all(cross$rna_viallabel %in% names(rsource)), all(cross$protein_viallabel %in% names(p20source)),
          all(p24design$viallabel %in% names(p24source)))
rna_log <- function(ensembl_ids) {
    counts <- as.matrix(rsource[unique_match(ensembl_ids, rsource$gene_id), as.character(cross$rna_viallabel)])
    stopifnot(all(is.finite(counts)), all(counts >= 0))
    log2(counts + 1)
}
rna_gene <- rna_log(unname(genes))
p20_gene <- as.matrix(p20source[unique_match(unname(features), p20source$feature_ID), as.character(cross$protein_viallabel)])
p24_gene <- as.matrix(p24source[unique_match(unname(features), p24source$feature_ID), as.character(p24design$viallabel)])
stopifnot(all(is.finite(p20_gene)), all(is.finite(p24_gene)),
          agree(p20_gene, p24_gene[, as.character(cross$protein_viallabel)], 0))
calibration <- read_tsv(hs, "results/score_gene_calibration.tsv")
in_pi <- tolower(calibration[[paste0(pi_id, "_member")]]) == "true"
pi_members <- calibration$gene_id[in_pi]
stopifnot(length(pi_members) == 63L, !any(genes %in% pi_members))
pi_log <- rna_log(pi_members)
pi <- colMeans(t(scale(t(pi_log))))
old_scores <- read_tsv(hs, "results/animal_program_scores.tsv")
old_scores <- old_scores[unique_match(cross$pid, old_scores$pid), ]
stopifnot(agree(pi, old_scores[[paste0("primary_gene_z__", pi_id)]]))

rfit <- read_csv(rna, "primary_gene_results.csv.gz")
p24fit <- read_csv(protein24, "primary_protein_results.csv.gz")
p20fit <- read_csv(protein20, "paired20_protein_results.csv.gz")
intersection <- read_tsv("project/ajrcmb_submission/intersection_colocalization/results/bulk_gene_level_intersections.tsv")
strict <- tolower(intersection$primary_intersection_eligible) == "true"
lipid_down <- strict & tolower(intersection$member_lipid) == "true" & intersection$intersection_category == "both_down"
stopifnot(sum(strict) == 8753L, sum(rfit$padj_fixed_family < .05, na.rm = TRUE) == 167L,
          sum(p24fit$padj_fixed_family < .05, na.rm = TRUE) == 104L,
          sum(p20fit$padj_fixed_family < .05, na.rm = TRUE) == 60L,
          sum(strict & tolower(intersection$member_PI) == "true") == 57L,
          sum(strict & tolower(intersection$member_cholesterol) == "true") == 18L,
          sum(strict & tolower(intersection$member_lipid) == "true") == 308L,
          setequal(intersection$gene_id[lipid_down], unname(genes)),
          all(tolower(intersection$member_PI[lipid_down]) == "false"),
          all(tolower(intersection$member_cholesterol[lipid_down]) == "false"))
archived <- do.call(rbind, lapply(names(genes), function(gene) {
    r <- rfit[unique_match(genes[[gene]], rfit$gene_id), ]
    p <- p20fit[unique_match(features[[gene]], p20fit$feature_ID), ]
    full <- p24fit[unique_match(features[[gene]], p24fit$feature_ID), ]
    eff_col <- "effect_standardized_log2_reference_ratio_difference"
    data.frame(
        gene, layer = c("RNA20", "protein24", "protein20"), n = c(r$n_animals, full$observed_N, p$observed_N),
        estimate = c(r$log2FoldChange, full[[eff_col]], p[[eff_col]]),
        scale = c("log2 fold change", rep("standardized log2 common-reference ratio difference", 2)),
        CI95_low = c(r$CI95_low, full$CI95_low, p$CI95_low),
        CI95_high = c(r$CI95_high, full$CI95_high, p$CI95_high),
        p_original = c(r$pvalue, full$pvalue, p$pvalue),
        q_original = c(r$padj_fixed_family, full$padj_fixed_family, p$padj_fixed_family),
        original_family_n = c(r$BH_family_n, sum(!is.na(p24fit$padj_fixed_family)), p$BH_family_n),
        model = c("DESeq2", "limma", "limma"), stringsAsFactors = FALSE
    )
}))
save_tsv(archived, "original_gene_effects.tsv")
rna_cage <- read_csv(rna, "registration_cage_gene_sensitivity.csv.gz")
rna_cage <- rna_cage[unique_match(unname(genes), rna_cage$gene_id), ]
rna_cage <- data.frame(gene = names(genes), rna_cage, check.names = FALSE)
save_tsv(rna_cage, "original_rna_cage_model_sensitivity.tsv")

# Saturated sex-by-training means with explicit ordering for interpretable contrasts.
cell_levels <- c("female_control", "female_8w", "male_control", "male_8w")
make_cell_design <- function(meta) {
    cell <- factor(paste(meta$sex, meta$training, sep = "_"), levels = cell_levels)
    stopifnot(!anyNA(cell), all(table(cell) > 0))
    mat <- model.matrix(~ 0 + cell)
    colnames(mat) <- cell_levels
    mat
}
make_plex_design <- function(meta) {
    model.matrix(~ factor(tmt_plex), meta)[, -1, drop = FALSE]
}
design <- make_cell_design(cross)
fulldesign <- make_cell_design(p24design)
stopifnot(all(colSums(design) == 5), all(colSums(fulldesign) == 6))
fit <- function(x, y) {
    model <- lm.fit(x, y)
    stopifnot(model$rank == ncol(x), model$df.residual > 0L)
    coefficients <- unname(model$coefficients)
    bread <- solve(crossprod(x))
    leverage <- rowSums((x %*% bread) * x)
    stopifnot(max(leverage) < 1 - 1e-9)
    weighted_design <- as.vector(model$residuals / (1 - leverage)) * x
    cov <- bread %*% crossprod(weighted_design) %*% bread
    list(coefficients = coefficients, covariance = cov, df = model$df.residual,
         n = nrow(x), design_rank = model$rank, max_leverage = max(leverage))
}
inference <- function(fitted, contrast) {
    estimate <- sum(contrast * fitted$coefficients)
    se <- sqrt(drop(contrast %*% fitted$covariance %*% contrast))
    critical <- qt(.975, df = fitted$df)
    data.frame(estimate, SE_HC3 = se,
        CI95_low = estimate - critical * se, CI95_high = estimate + critical * se,
        p = 2 * pt(abs(estimate / se), df = fitted$df, lower.tail = FALSE),
        n = fitted$n, df = fitted$df, rank = fitted$design_rank, max_leverage = fitted$max_leverage)
}
fit_link <- function(x, outcome, predictor) {
    alternative <- fit(cbind(x, predictor), outcome)
    slope <- inference(alternative, c(rep(0, ncol(x)), 1))
    xresid <- lm.fit(x, predictor)$residuals
    yresid <- lm.fit(x, outcome)$residuals
    slope$partial_r <- cor(xresid, yresid)
    stopifnot(agree(slope$estimate, sum(xresid * yresid) / sum(xresid^2)))
    slope
}
contrast_vectors <- list(female = c(-1, 1, 0, 0), male = c(0, 0, -1, 1),
                         equal_sex_mean = c(-.5, .5, -.5, .5), male_minus_female = c(1, -1, -1, 1))
cell_summary <- function(fitted) {
    do.call(rbind, lapply(names(contrast_vectors), function(term) {
        used <- inference(fitted, contrast_vectors[[term]])
        data.frame(contrast = term, used)
    }))
}
standardize <- function(x) as.vector(scale(x))
program_effects <- read_tsv(hs, "results/program_group_effects.tsv")
original_pi <- subset(program_effects, pathway_id == pi_id & contrast == "equal_sex_average_training")
replayed_pi <- inference(fit(design, as.vector(pi)), contrast_vectors$equal_sex_mean)
stopifnot(agree(replayed_pi$estimate, original_pi$estimate), agree(replayed_pi$CI95_low, original_pi$CI95_low),
          agree(replayed_pi$CI95_high, original_pi$CI95_high), agree(replayed_pi$p, original_pi$p_HC3_t),
          agree(p.adjust(program_effects$p_HC3_t, method = "BH", n = 12L), program_effects$q_BH12_exploratory))
save_tsv(original_pi, "original_PI63_training_effect.tsv")
old_links <- read_tsv(hs, "results/conditional_associations.tsv")
for (idx in seq_along(genes)) {
    g <- names(genes)[idx]
    concordance <- fit_link(design, p20_gene[idx, ], rna_gene[idx, ])
    old <- old_links[old_links$relationship == g, ]
    stopifnot(agree(concordance$estimate, old$estimate), agree(concordance$SE_HC3, old$SE_HC3),
              agree(concordance$partial_r, old$partial_r), agree(concordance$p, old$p_HC3_t))
}
outcomes <- rbind(rna_gene, p20_gene)
annotation <- data.frame(gene = rep(names(genes), 2), layer = rep(c("RNA20", "protein20"), each = 2))
y <- standardize(pi)
sensitivity_groups <- lapply(cross$pid, function(pid) which(cross$pid != pid))
names(sensitivity_groups) <- paste0("omit_animal_", cross$pid)
for (i in 1:8) {
    label <- sprintf("cage_restriction_%02d", i)
    cage <- read_csv(rna, paste0(label, "_sample_design.csv"))
    chosen <- sort(unique_match(cage$pid, cross$pid))
    stopifnot(length(chosen) == 17L, sum(cross$sex[chosen] == "male") == 10L)
    sensitivity_groups[[label]] <- chosen
}
contrasts <- list()
links <- list()
influence <- list()
full_group <- list()
full_influence <- list()
animal_values <- cross[c("pid", "sex", "training", "tmt_plex")]
animal_values$fixed_PI63_gene_z_average <- as.vector(pi)
for (i in seq_len(nrow(annotation))) {
    ann <- annotation[i, , drop = FALSE]
    rownames(ann) <- NULL
    v <- as.vector(outcomes[i, ])
    x <- standardize(v)
    animal_values[[paste(ann$gene, ann$layer, sep = "_")]] <- v
    contrasts[[i]] <- cbind(ann, cell_summary(fit(design, v)))
    links[[i]] <- cbind(ann, fit_link(design, y, x))
    diag_rows <- lapply(names(sensitivity_groups), function(specification) {
        keep <- sensitivity_groups[[specification]]
        cbind(ann, specification, n = length(keep),
            training_equal_sex_mean = sum(fit(design[keep, ], v[keep])$coefficients * contrast_vectors$equal_sex_mean),
            PI_link_standardized = fit_link(design[keep, ], y[keep], x[keep])$estimate)
    })
    if (ann$layer == "protein20") {
        technical <- cbind(design, make_plex_design(cross))
        plex_fit <- fit(technical, v)
        diag_rows[[length(diag_rows) + 1]] <- cbind(ann, specification = "adjust_TMT_plex", n = length(v),
            training_equal_sex_mean = sum(plex_fit$coefficients[1:4] * contrast_vectors$equal_sex_mean),
            PI_link_standardized = fit_link(technical, y, x)$estimate)
    }
    influence[[i]] <- do.call(rbind, diag_rows)
}
for (i in seq_along(genes)) {
    gene <- names(genes)[i]
    v <- as.vector(p24_gene[i, ])
    full_group[[i]] <- cbind(gene, layer = "protein24", cell_summary(fit(fulldesign, v)))
    full_influence[[i]] <- do.call(rbind, lapply(sort(unique(p24design$tmt_plex)), function(plex) {
        keep <- which(p24design$tmt_plex != plex)
        additive <- model.matrix(~ factor(sex) + factor(training, levels = c("control", "8w")), p24design[keep, ])
        data.frame(gene, omitted_plex = plex, n = length(keep), training_coefficient = fit(additive, v[keep])$coefficients[3])
    }))
}
contrasts <- do.call(rbind, contrasts)
main <- contrasts$contrast == "male_minus_female"
contrasts$q_BH4_interaction <- NA_real_
contrasts$q_BH4_interaction[main] <- p.adjust(contrasts$p[main], method = "BH", n = 4L)
contrasts$p[!main] <- NA_real_
names(contrasts)[names(contrasts) == "p"] <- "p_HC3_interaction"
full_group <- do.call(rbind, full_group)
full_group$p <- NULL
links <- do.call(rbind, links)
links$q_BH4_exploratory <- p.adjust(links$p, method = "BH", n = 4L)
names(links)[names(links) == "p"] <- "p_HC3"
influence <- do.call(rbind, influence)
influence$diagnostic <- ifelse(startsWith(influence$specification, "omit_animal"), "leave_one_animal",
                             ifelse(startsWith(influence$specification, "cage"), "registered_cage_subset", "TMT_plex_adjustment"))
full_influence <- do.call(rbind, full_influence)
for (i in seq_along(genes)) {
    g <- names(genes)[i]
    eq <- full_group$estimate[full_group$gene == g & full_group$contrast == "equal_sex_mean"]
    eq20 <- contrasts$estimate[contrasts$gene == g & contrasts$layer == "protein20" & contrasts$contrast == "equal_sex_mean"]
    stopifnot(agree(eq, archived$estimate[archived$gene == g & archived$layer == "protein24"]),
              agree(eq20, archived$estimate[archived$gene == g & archived$layer == "protein20"]))
}
save_tsv(contrasts, "paired20_group_contrasts.tsv")
save_tsv(full_group, "protein24_descriptive_group_contrasts.tsv")
save_tsv(links, "PI_gene_conditional_links.tsv")
save_tsv(influence, "paired20_influence_diagnostics.tsv")
save_tsv(full_influence, "protein24_leave_one_plex.tsv")
save_tsv(animal_values, "paired20_plot_source.tsv")
summary <- do.call(rbind, lapply(split(influence, list(influence$gene, influence$layer, influence$diagnostic), drop = TRUE), function(x) {
    data.frame(x[1, c("gene", "layer", "diagnostic")], fits = nrow(x),
               training_min = min(x$training_equal_sex_mean), training_max = max(x$training_equal_sex_mean),
               PI_link_min = min(x$PI_link_standardized), PI_link_max = max(x$PI_link_standardized))
}))
save_tsv(summary, "paired20_influence_summary.tsv")
cat("PASS: crosswalk, unique features, original thresholds and intersection, protein restriction, fixed PI63 score/effect, and existing conditional links.\n")
