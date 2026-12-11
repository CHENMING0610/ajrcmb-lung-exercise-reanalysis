#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript analysis/fit_public_counts.R INPUT_DIR OUTPUT_DIR")
input <- normalizePath(args[1L], mustWork = TRUE)
output <- args[2L]
dir.create(output, showWarnings = FALSE, recursive = TRUE)

for (pkg in c("edgeR", "digest")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install R package ", pkg)
}

emit <- function(x, file) {
    write.table(x, file.path(output, file), sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}

manifest <- read.delim(file.path(input, "source_manifest.tsv"), check.names = FALSE)
paths <- file.path(input, manifest$path)
stopifnot(nrow(manifest) == 7L, !anyDuplicated(manifest$path),
          all(file.info(paths)$size == manifest$bytes))
checksums <- vapply(paths, digest::digest, "", algo = "sha256", file = TRUE, serialize = FALSE)
stopifnot(identical(unname(checksums), manifest$sha256))
tissue_names <- c("Lung", "Heart", "Liver")
endpoints <- c(tissue_names, "Lung_minus_heart", "Lung_minus_liver",
               "Heart_minus_liver", "Lung_minus_comparators")

load_motrpac <- function(name) {
    env <- new.env(parent = emptyenv())
    loaded <- load(file.path(input, "motrpac", paste0(name, ".rda")), envir = env)
    stopifnot(identical(loaded, name))
    env[[name]]
}

read_motrpac <- function() {
    meta <- load_motrpac("TRNSCRPT_META")
    pheno <- load_motrpac("PHENO")
    source <- subset(meta, Tissue %in% paste(tissue_names, "Powder") &
                            Sample_category == "study" & Phase == "PASS1B-06")
    pheno <- pheno[match(source$viallabel, pheno$viallabel), ]
    stopifnot(nrow(source) == 150L, !anyNA(pheno$pid),
              identical(as.character(source$PID), as.character(pheno$pid)),
              all(table(source$PID, source$Tissue) == 1L))
    keep <- pheno$key.sacrificetime == "8 weeks of training or control time (phase 1b)" &
        pheno$group %in% c("control", "8w")
    source <- source[keep, ]
    pheno <- pheno[keep, ]
    stopifnot(all(pheno$tissue == toupper(sub(" Powder$", "", source$Tissue))))
    invisible(Sys.setlocale("LC_TIME", "C"))
    dates <- as.character(as.Date(pheno$key.d_sacrifice, "%d%b%Y"))
    stopifnot(!anyNA(dates))
    map <- data.frame(cohort = "MoTrPAC", pid = as.character(pheno$pid),
                      tissue = sub(" Powder$", "", source$Tissue), sample_name = source$viallabel,
                      sex = as.character(pheno$sex), arm = as.character(pheno$group),
                      collection_date = dates, zt = "", gsm = "", biosample = "", srx = "",
                      series = "GSE242354", extraction_plate = source$RNA_extr_plate_ID,
                      library_batch = source$Lib_batch_ID, sequencing_batch = source$Seq_batch,
                      lane = source$Seq_flowcell_lane, check.names = FALSE)
    target <- "ENSRNOG00000020480"
    assets <- setNames(paste0("TRNSCRPT_", toupper(tissue_names), "_RAW_COUNTS"), tissue_names)
    matrices <- lapply(assets, function(asset) {
        source_counts <- load_motrpac(asset)
        rownames(source_counts) <- source_counts$feature_ID
        source_counts[, setdiff(names(source_counts), "feature_ID"), drop = FALSE]
    })
    map$count_file <- file.path("motrpac", paste0(assets[map$tissue], ".rda"))
    map$metadata_files <- "motrpac/TRNSCRPT_META.rda + motrpac/PHENO.rda"
    list(map = map, matrices = matrices, target = target, exposed_arm = "8w")
}

read_reds <- function() {
    count_file <- "reds/GSE243060_RED-S_mouse_tissue_expression_raw_counts_v1.csv.gz"
    meta_file <- "reds/GSE243060_series_matrix.txt.gz"
    lines <- readLines(gzfile(file.path(input, meta_file), encoding = "UTF-8"))
    lines <- grep("^!Sample_", lines, value = TRUE)
    fields <- strsplit(gsub('"', "", lines, fixed = TRUE), "\t", fixed = TRUE)
    keys <- vapply(fields, "[", "", 1L)
    get <- function(key) {
        index <- which(keys == key)
        stopifnot(length(index) == 1L)
        fields[[index]][-1L]
    }
    tissue <- get("!Sample_source_name_ch1")
    selection <- tissue %in% tissue_names
    characteristics <- fields[keys == "!Sample_characteristics_ch1"]
    characteristic <- function(label) {
        key <- paste0(label, ": ")
        index <- vapply(characteristics, function(row) startsWith(row[2L], key), logical(1))
        stopifnot(sum(index) == 1L)
        sub(paste0("^", key), "", characteristics[index][[1L]][-1L])[selection]
    }
    relation <- function(prefix) {
        entries <- fields[keys == "!Sample_relation"]
        index <- vapply(entries, function(row) startsWith(row[2L], prefix), logical(1))
        stopifnot(sum(index) == 1L)
        entries[index][[1L]][-1L][selection]
    }
    descriptions <- fields[keys == "!Sample_description"]
    library_description <- vapply(descriptions, function(row) grepl("^[0-9]+_", row[2L]), logical(1))
    stopifnot(sum(library_description) == 1L)
    library <- descriptions[library_description][[1L]][-1L][selection]
    tokens <- strsplit(library, "_", fixed = TRUE)
    pid <- vapply(tokens, "[", "", 1L)
    sex <- characteristic("Sex")
    arm <- characteristic("treatment")
    zt <- characteristic("zeitgeber time")
    stopifnot(all(lengths(tokens) %in% c(5L, 6L)),
              identical(tissue[selection], characteristic("tissue")),
              identical(vapply(tokens, "[", "", 2L), toupper(substr(sex, 1L, 1L))),
              identical(vapply(tokens, function(x) tail(x, 2L)[1L], ""), toupper(tissue[selection])))
    map <- data.frame(cohort = "REDs", pid = pid, tissue = tissue[selection],
                      sample_name = library, sex = sex, arm = arm, collection_date = "", zt = zt,
                      gsm = get("!Sample_geo_accession")[selection],
                      biosample = sub("^.*(SAMN[0-9]+)$", "\\1", relation("BioSample:")),
                      srx = sub("^.*(SRX[0-9]+)$", "\\1", relation("SRA:")),
                      series = "GSE243060", extraction_plate = "", library_batch = "",
                      sequencing_batch = "", lane = "", count_file = count_file,
                      metadata_files = meta_file)
    stopifnot(all(grepl("^SAMN[0-9]+$", map$biosample)), all(grepl("^SRX[0-9]+$", map$srx)),
              !anyDuplicated(map$gsm))
    source_counts <- read.csv(file.path(input, count_file), check.names = FALSE, fileEncoding = "UTF-8-BOM")
    target <- "ENSMUSG00000010663"
    feature_ids <- sub("\\.[0-9]+$", "", source_counts$ENSMUSG)
    stopifnot(sum(feature_ids == target) == 1L, source_counts$Symbol[feature_ids == target] == "Fads1",
              all(paste0("X", library) %in% names(source_counts)))
    matrices <- setNames(lapply(tissue_names, function(tissue) {
        libraries <- map$sample_name[map$tissue == tissue]
        mat <- source_counts[, paste0("X", libraries), drop = FALSE]
        # Keep every feature in the library totals, including any non-target repeated ID.
        rownames(mat) <- make.unique(feature_ids)
        names(mat) <- libraries
        mat
    }), tissue_names)
    list(map = map, matrices = matrices, target = target, exposed_arm = "Deficient")
}

prepare_cohort <- function(source) {
    map <- source$map
    stopifnot(!anyDuplicated(map[c("pid", "tissue")]), !anyDuplicated(map$sample_name),
              all(table(map$pid, map$tissue) == 1L))
    bio <- c("cohort", "pid", "sex", "arm", "collection_date", "zt")
    animals <- map[map$tissue == "Lung", bio]
    animals <- animals[order(as.integer(animals$pid)), , drop = FALSE]
    animals$treated <- as.integer(animals$arm == source$exposed_arm)
    stopifnot(identical(sort(unique(animals$sex)), c("female", "male")),
              setequal(unique(animals$treated), 0:1))
    if (unique(animals$cohort) == "MoTrPAC") {
        stopifnot(nrow(animals) == 20L, all(table(animals$sex, animals$treated) == 5L))
        animals$block <- interaction(animals$sex, animals$collection_date)
        arm_by_date <- table(animals$block, animals$treated)
        shared <- rownames(arm_by_date)[rowSums(arm_by_date > 0L) == 2L]
        animals$shared_date <- animals$block %in% shared
        stopifnot(length(shared) == 4L, sum(animals$shared_date) == 11L)
    } else {
        stopifnot(nrow(animals) == 24L, setequal(animals$zt, c("ZT05", "ZT17")),
                  all(table(animals$sex, animals$zt, animals$treated) == 3L))
        animals$shared_date <- NA
    }
    data <- animals
    uq <- animals
    maps <- lapply(tissue_names, function(tissue) {
        libraries <- map[map$tissue == tissue, ]
        libraries <- libraries[match(animals$pid, libraries$pid), ]
        stopifnot(all(libraries[, bio] == animals[, bio]))
        counts <- as.matrix(source$matrices[[tissue]][, libraries$sample_name, drop = FALSE])
        stopifnot(sum(rownames(counts) == source$target) == 1L, all(is.finite(counts)),
                  all(counts >= 0), all(counts == round(counts)))
        library <- edgeR::DGEList(counts)
        background <- rowSums(edgeR::cpm(library) >= 1) >= 3L
        kept <- library[background, , keep.lib.sizes = TRUE]
        tmm_factor <- edgeR::calcNormFactors(kept, method = "TMM")$samples$norm.factors
        uq_factor <- edgeR::calcNormFactors(kept, method = "upperquartile")$samples$norm.factors
        library$samples$norm.factors <- tmm_factor
        tmm_values <- edgeR::cpm(library, log = TRUE, prior.count = 0.5)[source$target, ]
        library$samples$norm.factors <- uq_factor
        uq_values <- edgeR::cpm(library, log = TRUE, prior.count = 0.5)[source$target, ]
        libraries$target_id <- source$target
        libraries$raw_count <- as.integer(counts[source$target, ])
        libraries$library_size <- library$samples$lib.size
        libraries$normalization_background_n <- sum(background)
        libraries$tmm_factor <- tmm_factor
        libraries$tmm_log2cpm <- as.numeric(tmm_values)
        libraries$uq_factor <- uq_factor
        libraries$uq_log2cpm <- as.numeric(uq_values)
        libraries$prior_count <- 0.5
        libraries$background_min_raw_cpm <- 1
        libraries$background_min_libraries <- 3L
        index <- match(libraries$count_file, manifest$path)
        stopifnot(all(!is.na(index)))
        libraries$count_sha256 <- manifest$sha256[index]
        libraries$count_url <- manifest$source[index]
        libraries
    })
    names(maps) <- tissue_names
    for (tissue in tissue_names) {
        data[[tissue]] <- maps[[tissue]]$tmm_log2cpm
        uq[[tissue]] <- maps[[tissue]]$uq_log2cpm
        data[[paste0(tolower(tissue), "_raw_count")]] <- maps[[tissue]]$raw_count
        data[[paste0(tolower(tissue), "_log2cpm")]] <- maps[[tissue]]$tmm_log2cpm
    }
    list(tmm = data, uq = uq, map = do.call(rbind, unname(maps)))
}

model_matrix <- function(x, specification) {
    if (specification == "rat_full") {
        x$cell <- factor(paste(x$sex, x$treated))
        design <- model.matrix(~ 0 + cell, x)
        weights <- ifelse(endsWith(colnames(design), " 1"), 0.5, -0.5)
    } else if (specification == "rat_shared") {
        x$block <- droplevels(x$block)
        x$female_trained <- x$treated * (x$sex == "female")
        x$male_trained <- x$treated * (x$sex == "male")
        design <- model.matrix(~ 0 + block + female_trained + male_trained, x)
        weights <- ifelse(endsWith(colnames(design), "_trained"), 0.5, 0)
    } else if (specification == "reds_saturated") {
        x$cell <- factor(paste(x$sex, x$zt, x$treated))
        design <- model.matrix(~ 0 + cell, x)
        weights <- ifelse(endsWith(colnames(design), " 1"), 0.25, -0.25)
    } else {
        stopifnot(specification == "reds_main")
        design <- model.matrix(~ treated + sex + zt, x)
        weights <- as.numeric(colnames(design) == "treated")
    }
    stopifnot(qr(design)$rank == ncol(design))
    list(design = design, weights = weights)
}

fit_endpoints <- function(x, specification) {
    x$Lung_minus_heart <- x$Lung - x$Heart
    x$Lung_minus_liver <- x$Lung - x$Liver
    x$Heart_minus_liver <- x$Heart - x$Liver
    x$Lung_minus_comparators <- x$Lung - rowMeans(x[c("Heart", "Liver")])
    model <- model_matrix(x, specification)
    X <- model$design
    inverse <- solve(crossprod(X))
    leverage <- rowSums((X %*% inverse) * X)
    stopifnot(all(leverage < 1 - 1e-8))
    df <- nrow(X) - ncol(X)
    critical <- qt(0.975, df)
    fits <- lapply(endpoints, function(endpoint) {
        fit <- lm.fit(X, x[[endpoint]])
        estimate <- sum(model$weights * fit$coefficients)
        scores <- X * (fit$residuals / (1 - leverage))
        se <- sqrt(sum((scores %*% inverse %*% model$weights)^2))
        data.frame(endpoint = endpoint, n = nrow(X), estimate = estimate,
                   lower = estimate - critical * se, upper = estimate + critical * se, se = se, df = df)
    })
    result <- do.call(rbind, fits)
    estimate <- setNames(result$estimate, endpoints)
    stopifnot(abs(estimate["Lung_minus_comparators"] -
                  mean(estimate[c("Lung_minus_heart", "Lung_minus_liver")])) < 1e-10,
              abs(estimate["Heart_minus_liver"] -
                  (estimate["Lung_minus_liver"] - estimate["Lung_minus_heart"])) < 1e-10)
    result
}

rat <- prepare_cohort(read_motrpac())
mouse <- prepare_cohort(read_reds())
fit <- function(data, cohort, variant, specification) {
    cbind(cohort = cohort, variant = variant, fit_endpoints(data, specification))
}
models <- rbind(
    fit(rat$tmm, "MoTrPAC", "Main", "rat_full"),
    fit(subset(rat$tmm, shared_date), "MoTrPAC", "Shared dates", "rat_shared"),
    fit(rat$uq, "MoTrPAC", "Upper quartile", "rat_full"),
    fit(mouse$tmm, "REDs", "Main", "reds_main"),
    fit(mouse$uq, "REDs", "Upper quartile", "reds_main"),
    fit(mouse$tmm, "REDs", "REDs saturated", "reds_saturated")
)
emit(models, "model_results.tsv")

cohort_difference <- function(rat_variant, mouse_variant, label) {
    rat <- subset(models, cohort == "MoTrPAC" & variant == rat_variant)
    mouse <- subset(models, cohort == "REDs" & variant == mouse_variant)
    stopifnot(identical(rat$endpoint, mouse$endpoint))
    rat_var <- rat$se^2
    mouse_var <- mouse$se^2
    total <- rat_var + mouse_var
    se <- sqrt(total)
    df <- total^2 / (rat_var^2 / rat$df + mouse_var^2 / mouse$df)
    estimate <- mouse$estimate - rat$estimate
    margin <- qt(0.975, df) * se
    data.frame(variant = label, endpoint = rat$endpoint, estimate = estimate,
               lower = estimate - margin, upper = estimate + margin, se = se, df = df)
}
between <- rbind(
    cohort_difference("Main", "Main", "Main"),
    cohort_difference("Shared dates", "Main", "MoTrPAC shared dates"),
    cohort_difference("Upper quartile", "Upper quartile", "Upper quartile"),
    cohort_difference("Main", "REDs saturated", "REDs saturated")
)
emit(between, "between_cohort.tsv")

loo <- function(animals, specification) {
    do.call(rbind, lapply(seq_len(nrow(animals)), function(i) {
        result <- fit_endpoints(animals[-i, , drop = FALSE], specification)
        cbind(cohort = animals$cohort[i], omitted_pid = animals$pid[i],
              result[c("endpoint", "n", "estimate", "lower", "upper")])
    }))
}
emit(rbind(loo(rat$tmm, "rat_full"), loo(mouse$tmm, "reds_main")), "leave_one_out.tsv")

animal_columns <- c("cohort", "pid", "sex", "arm", "treated", "collection_date", "zt", "shared_date",
                    paste0(tolower(tissue_names), "_raw_count"),
                    paste0(tolower(tissue_names), "_log2cpm"))
emit(rbind(rat$tmm[animal_columns], mouse$tmm[animal_columns]), "animal_values.tsv")
emit(rbind(rat$map, mouse$map), "library_map.tsv")
writeLines(capture.output(sessionInfo()), file.path(output, "session_info.txt"))
