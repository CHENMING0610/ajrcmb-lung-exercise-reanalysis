#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript run_background.R REPLAY_DIR FAMILY_TSV ENSEMBL_TSV OUTPUT_DIR")
}
replay <- normalizePath(args[1L], mustWork = TRUE)
family_file <- args[2L]
homology_file <- args[3L]
destination <- args[4L]
dir.create(destination, recursive = TRUE, showWarnings = FALSE)

# Reuse the released input checks, paired mapping, and model definitions.
release_script <- readLines(file.path(replay, "analysis", "fit_public_counts.R"))
entry <- match("rat <- prepare_cohort(read_motrpac())", release_script)
stopifnot(!is.na(entry))
released <- new.env()
released$commandArgs <- function(trailingOnly) {
    c(file.path(replay, "inputs"), destination)
}
eval(parse(text = release_script[seq_len(entry - 1L)]), envir = released)
rats <- released$read_motrpac()
mice <- released$read_reds()
organs <- released$tissue_names

family <- read.delim(family_file, check.names = FALSE)[c("gene_id", "gene_symbol")]
stopifnot(nrow(family) == 308L, !anyDuplicated(family$gene_id))
family <- family[order(family$gene_id), ]
rownames(family) <- NULL

export <- read.delim(homology_file, check.names = FALSE, colClasses = "character",
                     quote = "", comment.char = "")
stopifnot(ncol(export) == 6L, names(export)[1L] == "Gene stable ID")
names(export) <- c("rat_id", "rat_symbol", "mouse_id", "mouse_symbol", "type", "confidence")
official <- unique(subset(export, type == "ortholog_one2one" & confidence == "1" &
                         grepl("^ENSRNOG", rat_id) & grepl("^ENSMUSG", mouse_id)))
unique_entry <- function(x) !(duplicated(x) | duplicated(x, fromLast = TRUE))
official <- official[unique_entry(official$rat_id) & unique_entry(official$mouse_id), ]
counts_file <- file.path(replay, "inputs", "reds",
    "GSE243060_RED-S_mouse_tissue_expression_raw_counts_v1.csv.gz")
count_header <- names(read.csv(counts_file, fileEncoding = "UTF-8-BOM", nrows = 0L))
stopifnot(identical(count_header[1:2], c("ENSMUSG", "Symbol")))
gene_metadata <- read.csv(counts_file, fileEncoding = "UTF-8-BOM",
    colClasses = c("character", "character", rep("NULL", length(count_header) - 2L)))
gene_metadata$ENSMUSG <- sub("\\.[0-9]+$", "", gene_metadata$ENSMUSG)
unique_mouse <- gene_metadata[unique_entry(gene_metadata$ENSMUSG) &
                              unique_entry(gene_metadata$Symbol) &
                              nzchar(gene_metadata$Symbol), ]
primary <- data.frame(method = "Ensembl_116_one_to_one_high_confidence",
    family, mouse_id = official$mouse_id[match(family$gene_id, official$rat_id)],
    mouse_symbol = official$mouse_symbol[match(family$gene_id, official$rat_id)])
symbol_index <- match(family$gene_symbol, unique_mouse$Symbol)
symbol_index[!unique_entry(family$gene_symbol) | !nzchar(family$gene_symbol)] <- NA_integer_
sensitivity <- data.frame(method = "exact_symbol_sensitivity", family,
    mouse_id = unique_mouse$ENSMUSG[symbol_index], mouse_symbol = unique_mouse$Symbol[symbol_index])

prepare <- function(cohort) {
    keys <- c("cohort", "pid", "sex", "arm", "collection_date", "zt")
    animal <- cohort$map[cohort$map$tissue == "Lung", keys]
    animal <- animal[order(as.integer(animal$pid)), ]
    animal$treated <- as.integer(animal$arm == cohort$exposed_arm)
    matrices <- lapply(organs, function(organ) {
        library <- cohort$map[cohort$map$tissue == organ, ]
        library <- library[match(animal$pid, library$pid), ]
        stopifnot(all(library[keys] == animal[keys]))
        counts <- as.matrix(cohort$matrices[[organ]][, library$sample_name, drop = FALSE])
        stopifnot(all(is.finite(counts)), all(counts >= 0), all(counts == round(counts)),
                  !anyDuplicated(rownames(counts)))
        dge <- edgeR::DGEList(counts)
        detected <- rowSums(edgeR::cpm(dge) >= 1)
        background <- dge[detected >= 3L, , keep.lib.sizes = TRUE]
        values <- lapply(c(TMM = "TMM", UQ = "upperquartile"), function(method) {
            dge$samples$norm.factors <- edgeR::calcNormFactors(background, method = method)$samples$norm.factors
            edgeR::cpm(dge, log = TRUE, prior.count = 0.5)
        })
        list(detected = detected, values = values)
    })
    names(matrices) <- organs
    list(animal = animal, matrices = matrices)
}
rat <- prepare(rats)
mouse <- prepare(mice)

# Measured features must have a unique stable count identifier before dot-ID collision suffixes.
is_mouse_duplicate <- !unique_entry(gene_metadata$ENSMUSG)
ambiguous_mouse_ids <- unique(gene_metadata$ENSMUSG[is_mouse_duplicate])

ranked_fields <- c("Lung", "Heart", "Liver", "Lung_minus_heart", "Lung_minus_liver", "Heart_minus_liver")

audit <- function(mapping) {
    for (organ in organs) {
        mapping[[paste0("rat_", organ, "_detect")]] <-
            as.integer(rat$matrices[[organ]]$detected[mapping$gene_id])
        mapping[[paste0("mouse_", organ, "_detect")]] <-
            as.integer(mouse$matrices[[organ]]$detected[mapping$mouse_id])
    }
    detect_fields <- grep("_detect$", names(mapping), value = TRUE)
    detected_everywhere <- rowSums(!is.na(mapping[detect_fields])) == length(detect_fields)
    expressed_everywhere <- rowSums(mapping[detect_fields] >= 3, na.rm = TRUE) == length(detect_fields)
    ambiguous_feature <- !is.na(mapping$mouse_id) & mapping$mouse_id %in% ambiguous_mouse_ids
    mapping$status <- ifelse(is.na(mapping$mouse_id), "no_unique_mapping",
        ifelse(ambiguous_feature, "ambiguous_mouse_count_feature",
        ifelse(!detected_everywhere, "id_absent_from_at_least_one_count_matrix",
        ifelse(!expressed_everywhere, "below_expression_threshold", "background"))))
    mapping
}

cohort_fit <- function(cohort, feature_ids, specification, scaling) {
    design <- released$model_matrix(cohort$animal, specification)
    organs_logcpm <- lapply(cohort$matrices, function(tissue) {
        t(tissue$values[[scaling]][feature_ids, , drop = FALSE])
    })
    x <- design$design
    inverse <- solve(crossprod(x))
    pred <- inverse %*% t(x)
    leverage <- rowSums((x %*% inverse) * x)
    factor <- c(design$weights %*% pred) / (1 - leverage)
    pair_values <- list(Lung_minus_heart = organs_logcpm$Lung - organs_logcpm$Heart,
        Lung_minus_liver = organs_logcpm$Lung - organs_logcpm$Liver,
        Heart_minus_liver = organs_logcpm$Heart - organs_logcpm$Liver)
    models <- lapply(c(organs_logcpm, pair_values), function(y) {
        betas <- pred %*% y
        residual <- y - x %*% betas
        list(estimate = c(design$weights %*% betas), variance = colSums((residual * factor)^2),
             df = nrow(x) - ncol(x))
    })
    stopifnot(all(abs(models$Lung_minus_liver$estimate - models$Lung_minus_heart$estimate -
                     models$Heart_minus_liver$estimate) < 1e-12))
    models
}

targets <- c("Fads1", "Cyp4b1")
mappings <- lapply(list(primary, sensitivity), audit)
fit <- function(input, scaling) {
    keep <- input$status == "background" |
        (input$gene_symbol %in% targets & input$status == "below_expression_threshold")
    data <- input[keep, c("method", "gene_id", "gene_symbol", "mouse_id", "mouse_symbol", "status")]
    data$scaling <- scaling
    stopifnot(any(data$status == "background"))
    fits <- list(rat = cohort_fit(rat, data$gene_id, "rat_full", scaling),
                 mouse = cohort_fit(mouse, data$mouse_id, "reds_main", scaling))
    for (endpoint in ranked_fields) {
        a <- fits$rat[[endpoint]]
        b <- fits$mouse[[endpoint]]
        diff <- b$estimate - a$estimate
        variance <- a$variance + b$variance
        df <- variance^2 / (a$variance^2 / a$df + b$variance^2 / b$df)
        margin <- qt(0.975, df) * sqrt(variance)
        data[[paste0("rat_", endpoint)]] <- a$estimate
        data[[paste0("mouse_", endpoint)]] <- b$estimate
        data[[paste0("B_", endpoint)]] <- diff
        data[[paste0("B_low95_", endpoint)]] <- diff - margin
        data[[paste0("B_high95_", endpoint)]] <- diff + margin
    }
    stopifnot(all(abs(data$B_Lung_minus_liver - data$B_Lung_minus_heart - data$B_Heart_minus_liver) < 1e-12))
    data$abs_B_Heart_minus_liver <- abs(data$B_Heart_minus_liver)
    in_background <- data$status == "background"
    data$background_n <- sum(in_background)
    data$rank_abs_B <- NA
    data$rank_abs_B[in_background] <- rank(-data$abs_B_Heart_minus_liver[in_background], ties.method = "min")
    data$fraction_at_least_as_large <- NA
    data$fraction_at_least_as_large[in_background] <-
        rank(-data$abs_B_Heart_minus_liver[in_background], ties.method = "max") / data$background_n[1L]
    swapped <- function(a, b) (a < 0 & b > 0) | (a > 0 & b < 0)
    data$sign_swap_rat <- swapped(data$rat_Lung_minus_heart, data$rat_Lung_minus_liver)
    data$sign_swap_mouse <- swapped(data$mouse_Lung_minus_heart, data$mouse_Lung_minus_liver)
    data$sign_swap_B <- swapped(data$B_Lung_minus_heart, data$B_Lung_minus_liver)
    data <- data[order(data$rank_abs_B, data$gene_id, na.last = TRUE), ]
    rownames(data) <- NULL
    data
}
results <- lapply(mappings, function(input) lapply(c("TMM", "UQ"), function(scaling) fit(input, scaling)))
summary <- lapply(unlist(results, recursive = FALSE), function(data) {
    x <- subset(data, status == "background")
    cuts <- quantile(x$abs_B_Heart_minus_liver, probs = c(.25, .50, .75, .90, .95, 1),
                     type = 7, names = FALSE)
    data.frame(method = x$method[1], scaling = x$scaling[1], n = nrow(x), q25 = cuts[1],
        median = cuts[2], q75 = cuts[3], q90 = cuts[4], q95 = cuts[5], max = cuts[6],
        sign_swap_rat_n = sum(x$sign_swap_rat), sign_swap_mouse_n = sum(x$sign_swap_mouse),
        sign_swap_B_n = sum(x$sign_swap_B))
})

audit_all <- do.call(rbind, mappings)
results_all <- do.call(rbind, unlist(results, recursive = FALSE))
summary_all <- do.call(rbind, summary)
report <- subset(results_all, gene_symbol %in% targets)
expect <- read.delim(file.path(replay, "results", "between_cohort.tsv"))
target <- subset(report, method == unique(primary$method) & gene_symbol == "Fads1")
for (endpoint in ranked_fields) {
    for (mode in c("Main", "Upper quartile")) {
        e <- expect[expect$variant == mode & expect$endpoint == endpoint, ]
        a <- subset(target, scaling == ifelse(mode == "Main", "TMM", "UQ"))
        stopifnot(nrow(e) == 1L, nrow(a) == 1L,
            all(abs(c(a[[paste0("B_", endpoint)]], a[[paste0("B_low95_", endpoint)]],
                      a[[paste0("B_high95_", endpoint)]]) - c(e$estimate, e$lower, e$upper)) < 1e-10))
    }
}
emit <- function(x, path) write.table(x, file.path(destination, path), sep = "\t",
    quote = FALSE, row.names = FALSE, na = "")
emit(audit_all, "mapping_and_expression_audit.tsv")
emit(as.data.frame(table(audit_all$method, audit_all$status)), "eligibility_counts.tsv")
emit(results_all, "all_gene_results.tsv")
emit(report, "candidate_results.tsv")
emit(summary_all, "background_summary.tsv")
writeLines(capture.output(sessionInfo()), file.path(destination, "session_info.txt"))
