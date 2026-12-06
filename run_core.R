args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || dir.exists(args[1L]) || file.exists(args[1L])) {
    stop("From the extracted package root: Rscript --vanilla run_core.R NEW_OUTPUT_DIRECTORY")
}
stopifnot(dir.exists("inputs"), dir.exists("expected"))
packages <- c("DESeq2", "edgeR", "limma", "statmod")
available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
if (!all(available)) stop("Install: ", paste(packages[!available], collapse = ", "))

out <- args[1L]
dir.create(out, recursive = TRUE)
emit <- function(data, filename) {
    write.table(data, file.path(out, filename), sep = "\t", quote = FALSE, row.names = FALSE)
}
read_expected <- function(filename) {
    read.delim(file.path("expected", filename), check.names = FALSE)
}
asset <- function(name) {
    storage <- new.env()
    stopifnot(identical(load(file.path("inputs", paste0(name, ".rda")), envir = storage), name))
    storage[[name]]
}

targets <- c(Fads1 = "ENSRNOG00000020480", Cyp4b1 = "ENSRNOG00000055078")
protein_targets <- c(Fads1 = "NP_445897.2", Cyp4b1 = "NP_058695.2")
labels <- c("female_control", "male_control", "female_8w", "male_8w")
contrast <- rbind(equal_sex = c(-0.5, -0.5, 0.5, 0.5), female = c(-1, 0, 1, 0),
                  male = c(0, -1, 0, 1), male_minus_female = c(1, -1, -1, 1))
design <- read.csv("inputs/rna20_design.csv", colClasses = "character")
groups <- factor(paste(design$sex, design$training, sep = "_"), levels = labels)
stopifnot(nrow(design) == 20L, !anyDuplicated(design$pid), all(table(groups) == 5L))

metadata <- asset("TRNSCRPT_META")
phenotype <- read.delim("inputs/phenotype_animal_fields.tsv", colClasses = "character")
tissue_profile <- function(tissue, object) {
    released <- subset(metadata, Tissue == tissue & Sample_category == "study" & Phase == "PASS1B-06")
    stopifnot(nrow(released) == 50L, !anyDuplicated(released$PID))
    matched <- released[match(design$pid, released$PID), ]
    vials <- as.character(matched$viallabel)
    pheno <- phenotype[match(vials, phenotype$viallabel), ]
    stopifnot(!anyNA(vials), !anyDuplicated(vials), identical(design$pid, as.character(pheno$pid)),
              identical(design$sex, as.character(pheno$registration.sex)),
              identical(ifelse(design$training == "8w", "training (phase 1b)", "control"),
                        as.character(pheno$key.intervention)),
              all(pheno$key.sacrificetime == "8 weeks of training or control time (phase 1b)"))
    source <- asset(object)
    stopifnot(!anyDuplicated(source$feature_ID), all(vials %in% names(source)))
    counts <- as.matrix(source[, vials])
    rownames(counts) <- source$feature_ID
    stopifnot(all(is.finite(counts)), all(counts >= 0), all(counts == round(counts)))
    dge <- edgeR::DGEList(counts)
    background <- rowSums(edgeR::cpm(dge) >= 1) >= 3L
    dge$samples$norm.factors <- edgeR::calcNormFactors(
        dge[background, , keep.lib.sizes = TRUE], method = "TMM"
    )$samples$norm.factors
    list(counts = counts, dge = dge, cpm = edgeR::cpm(dge, log = TRUE, prior.count = 0.5),
         detected = rowSums(counts >= 10L), matched = matched, vials = vials, pheno = pheno,
         released_pids = as.character(released$PID))
}

lung <- tissue_profile("Lung Powder", "TRNSCRPT_LUNG_RAW_COUNTS")
heart <- tissue_profile("Heart Powder", "TRNSCRPT_HEART_RAW_COUNTS")
stopifnot(identical(lung$vials, design$viallabel), setequal(lung$released_pids, heart$released_pids))

prot_design <- read.delim("inputs/protein24_design.tsv", colClasses = "character")
prot_meta <- asset("PROT_META")
prot_pos <- match(prot_design$viallabel, as.character(prot_meta$viallabel))
prot_pheno <- phenotype[match(prot_design$viallabel, phenotype$viallabel), ]
stopifnot(nrow(prot_design) == 24L, !anyDuplicated(prot_design$pid), !anyDuplicated(prot_design$viallabel),
          !anyNA(prot_pos), identical(prot_design$tmt_plex, as.character(prot_meta$tmt_plex[prot_pos])),
          identical(prot_design$pid, as.character(prot_pheno$pid)),
          identical(prot_design$sex, as.character(prot_pheno$registration.sex)),
          identical(ifelse(prot_design$training == "8w", "training (phase 1b)", "control"),
                    as.character(prot_pheno$key.intervention)),
          all(prot_pheno$key.sacrificetime == "8 weeks of training or control time (phase 1b)"),
          all(table(prot_design$tmt_plex, prot_design$sex, prot_design$training) == 1L))
prot_design$matched20 <- prot_design$matched20 == "TRUE"
extra <- prot_design[!prot_design$matched20, ]
stopifnot(setequal(design$pid, prot_design$pid[prot_design$matched20]), nrow(extra) == 4L,
          all(table(extra$sex, extra$training) == 1L), !any(extra$pid %in% lung$released_pids))
prot_positions <- match(design$pid, prot_design$pid)
stopifnot(identical(design$sex, prot_design$sex[prot_positions]),
          identical(design$training, prot_design$training[prot_positions]))
crosswalk <- data.frame(pid = design$pid, sex = design$sex, group = design$training,
                        registration_cage = design$registration_cage_key,
                        lung_rna_vial = lung$vials, heart_rna_vial = heart$vials,
                        lung_protein_vial = prot_design$viallabel[prot_positions],
                        protein_plex = prot_design$tmt_plex[prot_positions],
                        hours_last_bout_to_death =
                            as.numeric(lung$pheno$calculated.variables.deathtime_after_train) / 3600)
emit(crosswalk, "crosswalk_rna20_lung_heart_protein.tsv")
emit(extra, "crosswalk_protein_only4.tsv")
fields <- c("RNA_extr_plate_ID", "Lib_batch_ID", "Seq_batch", "Seq_flowcell_lane")
batch <- do.call(rbind, lapply(list(lung = lung, heart = heart), function(profile) {
    do.call(rbind, lapply(fields, function(field) {
        counts <- as.data.frame(table(batch = profile$matched[[field]], group = groups,
                                      useNA = "ifany"), stringsAsFactors = FALSE)
        data.frame(tissue = profile$matched$Tissue[1L], field = field, counts)
    }))
}))
emit(batch, "rna_batch_balance.tsv")

# A saturated four-cell mean model has leverage 1/n in each cell.
# For each cell the HC3 variance of its mean is sum(residuals^2)/(n-1)^2.
hc3 <- function(values, cells, weights = contrast["equal_sex", , drop = FALSE]) {
    stopifnot(all(levels(cells) == labels), all(table(cells) >= 2), ncol(values) == length(cells))
    means <- vapply(labels, function(label) rowMeans(values[, cells == label, drop = FALSE]),
                    numeric(nrow(values)))
    var_means <- vapply(labels, function(label) {
        use <- cells == label
        ss <- rowSums((values[, use, drop = FALSE] - means[, label])^2)
        ss / (sum(use) - 1)^2
    }, numeric(nrow(values)))
    # vapply simplifies a single-row matrix to a vector.
    means <- matrix(means, nrow = nrow(values))
    var_means <- matrix(var_means, nrow = nrow(values))
    estimate <- means %*% t(weights)
    se <- sqrt(var_means %*% t(weights^2))
    df <- ncol(values) - length(labels)
    critical <- qt(.975, df)
    data.frame(feature_id = rep(rownames(values), times = nrow(weights)),
               contrast = rep(rownames(weights), each = nrow(values)), n_animals = ncol(values),
               df = df, estimate = as.numeric(estimate), se = as.numeric(se),
               CI95_low = as.numeric(estimate - critical * se), CI95_high = as.numeric(estimate + critical * se),
               p = as.numeric(2 * pt(-abs(estimate / se), df)))
}

values <- list(lung = lung$cpm[targets, ], heart = heart$cpm[targets, ],
               paired_diff = lung$cpm[targets, ] - heart$cpm[targets, ])
selected <- do.call(rbind, lapply(names(values), function(tissue) {
    fit <- hc3(values[[tissue]], groups, contrast)
    fit$gene <- names(targets)[match(fit$feature_id, targets)]
    data.frame(analysis = tissue, fit)
}))
selected$q_BH2 <- NA_real_
q2_rows <- selected$analysis == "paired_diff" & selected$contrast == "equal_sex"
q2 <- setNames(p.adjust(selected$p[q2_rows], "BH"), selected$feature_id[q2_rows])
selected$q_BH2[q2_rows] <- q2[selected$feature_id[q2_rows]]
emit(selected, "S5_paired_RNA.tsv")
figure <- subset(selected, contrast == "equal_sex")
figure$unit <- "TMM log2 CPM"
emit(figure, "Figure1_source.tsv")
for (gene in names(targets)) {
    id <- targets[[gene]]
    crosswalk[[paste0(gene, "_lung_count")]] <- lung$counts[id, ]
    crosswalk[[paste0(gene, "_heart_count")]] <- heart$counts[id, ]
    crosswalk[[paste0(gene, "_lung_log2_CPM")]] <- values$lung[id, ]
    crosswalk[[paste0(gene, "_heart_log2_CPM")]] <- values$heart[id, ]
    crosswalk[[paste0(gene, "_paired_difference")]] <- values$paired_diff[id, ]
}
emit(crosswalk, "Figure1_animal_values.tsv")

# Table S5 sensitivities preserve the main-sample TMM factors when dropping animals.
frozen_norm <- function(object, vials) {
    matrix <- asset(object)
    stopifnot(all(vials %in% names(matrix)), all(targets %in% matrix$feature_ID))
    columns <- as.matrix(matrix[match(targets, matrix$feature_ID), vials])
    rownames(columns) <- targets
    columns
}
published_tmm <- frozen_norm("TRNSCRPT_LUNG_NORM_DATA", lung$vials) -
                 frozen_norm("TRNSCRPT_HEART_NORM_DATA", heart$vials)
specs <- list(public_TMM = published_tmm)
for (prior in c(0.25, 1)) {
    specs[[paste0("prior_count_", prior)]] <- edgeR::cpm(lung$dge, log = TRUE, prior.count = prior)[targets, ] -
                                           edgeR::cpm(heart$dge, log = TRUE, prior.count = prior)[targets, ]
}
sensitivity <- do.call(rbind, lapply(names(specs), function(name) {
    data.frame(specification = name, hc3(specs[[name]], groups))
}))
emit(sensitivity, "S5_normalization_sensitivity.tsv")

cages <- split(seq_len(nrow(design)), design$registration_cage_key)
cage_sets <- expand.grid(unname(cages), KEEP.OUT.ATTRS = FALSE)
stopifnot(length(cages) == 17L, nrow(cage_sets) == 8L)
loo <- lapply(seq_len(nrow(design)), function(i) {
    keep <- setdiff(seq_len(nrow(design)), i)
    data.frame(kind = "LOO", omission = design$pid[i],
               hc3(values$paired_diff[, keep], groups[keep]))
})
cage <- lapply(seq_len(nrow(cage_sets)), function(i) {
    keep <- sort(as.integer(cage_sets[i, ]))
    dropped <- setdiff(seq_len(nrow(design)), keep)
    data.frame(kind = "registered_cage_restriction", omission = paste(design$pid[dropped], collapse = ","),
               hc3(values$paired_diff[, keep], groups[keep]))
})
influence <- do.call(rbind, c(loo, cage))
emit(influence, "S5_influence.tsv")

# Broad testing scope. Both families use identical paired estimands.
universe <- read.delim("inputs/candidate_search_universe.tsv.gz")
lipid <- universe$gene_id[tolower(universe$member_lipid) == "true"]
eligible <- intersect(names(lung$detected[lung$detected >= 5L]),
                      names(heart$detected[heart$detected >= 5L]))
stopifnot(length(lipid) == 308L, !anyDuplicated(lipid), length(eligible) == 13864L,
          sum(lipid %in% eligible) == 295L)
broad <- hc3(lung$cpm[eligible, ] - heart$cpm[eligible, ], groups)
broad$gene_symbol <- universe$gene_symbol[match(broad$feature_id, universe$gene_id)]
broad$q_full <- p.adjust(broad$p, "BH")
broad$rank_full <- rank(broad$p)
lip <- broad[match(lipid, broad$feature_id), ]
lip$feature_id <- lipid
lip$q_lipid308 <- p.adjust(lip$p, "BH", n = length(lipid))
lip$rank_lipid <- rank(lip$p, na.last = "keep")
lip$status <- ifelse(is.na(lip$p), "BELOW_GATE_OR_NO_MATCH", "TESTED")
lip$n_ge10_lung <- as.integer(lung$detected[lipid])
lip$n_ge10_heart <- as.integer(heart$detected[lipid])
focal <- lip[match(targets, lip$feature_id), ]
focal$q_original_two <- q2[focal$feature_id]
emit(broad[order(broad$p), ], "S12_dual_tissue.tsv")
emit(lip[order(lip$p), ], "S12_lipid308.tsv")
emit(focal, "S12_candidates.tsv")

# Refit the original lung screen models. Stored estimates are only used for QA.
deseq_counts <- lung$counts[lung$detected >= 5L, ]
storage.mode(deseq_counts) <- "integer"
sample_data <- data.frame(sex = factor(design$sex, c("female", "male")),
                          training = factor(design$training, c("control", "8w")),
                          row.names = lung$vials)
dds <- DESeq2::DESeqDataSetFromMatrix(deseq_counts, sample_data, design = ~ sex + training)
dds <- DESeq2::DESeq(dds, fitType = "parametric", minReplicatesForReplace = Inf, quiet = TRUE)
rna <- DESeq2::results(dds, contrast = c("training", "8w", "control"), independentFiltering = FALSE)
rna_family <- nrow(rna)
rna_full <- data.frame(feature_id = rownames(rna), estimate = rna$log2FoldChange,
                       CI95_low = rna$log2FoldChange - qnorm(.975) * rna$lfcSE,
                       CI95_high = rna$log2FoldChange + qnorm(.975) * rna$lfcSE,
                       p = rna$pvalue, q = p.adjust(rna$pvalue, "BH", n = rna_family))
stopifnot(rna_family == 15893L, sum(is.finite(rna$pvalue)) == 15886L,
          sum(rna_full$q < .05, na.rm = TRUE) == 167L)
emit(rna_full, "S2_RNA20_all_features.tsv")
extract_targets <- function(results, features, cohort, n) {
    rows <- results[match(features, results$feature_id), ]
    data.frame(gene = names(features), cohort = cohort, n = n, family_n = nrow(results), rows)
}
table1 <- extract_targets(rna_full, targets, "RNA20", 20)
raw_protein <- asset("PROT_LUNG_NORM_DATA")
eligible_protein <- read.delim("inputs/protein_features.tsv")$feature_ID
stopifnot(length(eligible_protein) == 10344L, !anyDuplicated(eligible_protein),
          all(eligible_protein %in% raw_protein$feature_ID))
for (n in c(20L, 24L)) {
    animals <- if (n == 20L) prot_design[prot_design$matched20, ] else prot_design
    tissue <- as.matrix(raw_protein[match(eligible_protein, raw_protein$feature_ID), animals$viallabel])
    factors <- data.frame(sex = factor(animals$sex, c("female", "male")),
                          training = factor(animals$training, c("control", "8w")))
    design_protein <- model.matrix(~ sex + training, factors)
    fit <- limma::eBayes(limma::lmFit(tissue, design_protein), robust = TRUE, trend = FALSE)
    half_width <- fit$stdev.unscaled[, 3] * sqrt(fit$s2.post) * qt(.975, fit$df.total)
    protein_full <- data.frame(feature_id = eligible_protein, estimate = fit$coefficients[, 3],
                               CI95_low = fit$coefficients[, 3] - half_width,
                               CI95_high = fit$coefficients[, 3] + half_width,
                               p = fit$p.value[, 3], q = p.adjust(fit$p.value[, 3], "BH"))
    stopifnot(sum(protein_full$q < .05) == if (n == 20L) 60L else 104L)
    cohort <- paste0("protein", n)
    emit(protein_full, paste0("S2_", cohort, "_all_features.tsv"))
    table1 <- rbind(table1, extract_targets(protein_full, protein_targets, cohort, n))
}
emit(table1, "S2_Table1_candidates.tsv")

# Check full precision values against separately archived exhibits and result tables.
compare <- function(actual, expected, keys, fields) {
    make_key <- function(data) do.call(paste, c(data[keys], sep = "|"))
    i <- match(make_key(expected), make_key(actual))
    stopifnot(!anyNA(i), !anyDuplicated(i))
    for (field in names(fields)) {
        actual_column <- actual[[field]][i]
        expected_column <- expected[[fields[[field]]]]
        if (!isTRUE(all.equal(actual_column, expected_column, tolerance = 1e-8, check.attributes = FALSE))) {
            stop("Archive comparator disagrees in field ", field)
        }
    }
}
shared_fields <- c(estimate = "estimate", CI95_low = "CI95_low", CI95_high = "CI95_high", p = "p")
compare(figure, read_expected("Figure1_source.tsv"), c("gene", "analysis"), c(shared_fields, q_BH2 = "q_BH2"))
compare(table1, read_expected("Table1_source.tsv"), c("gene", "cohort"),
        c(shared_fields, q = "q", family_n = "family_n", n = "n", feature_id = "feature_id"))
reference <- read_expected("TableS12_full_precision.tsv")
names(reference)[names(reference) == "gene_id"] <- "feature_id"
paired_fields <- c(estimate = "paired_estimate", CI95_low = "low95", CI95_high = "high95", p = "p",
                   q_full = "q_full")
compare(focal, reference, "feature_id", c(paired_fields, q_lipid308 = "q_lipid308",
                                          q_original_two = "q_original_two", rank_lipid = "rank_lipid"))
for (x in list(list(file = "S12_dual_tissue.tsv", result = broad, extra = c(rank_full = "rank_full")),
               list(file = "S12_lipid308.tsv", result = lip, extra = c(q_lipid308 = "q_lipid308", rank_lipid = "rank_lipid")))) {
    reference <- read_expected(x$file)
    names(reference)[names(reference) == "gene_id"] <- "feature_id"
    compare(x$result, reference, "feature_id", c(paired_fields, x$extra))
}
archived_influence <- subset(read_expected("S5_influence.tsv"), analysis == "paired_diff")
archived_influence$feature_id <- unname(targets[archived_influence$gene])
archived_influence$kind[archived_influence$kind == "cage_restriction"] <- "registered_cage_restriction"
for (gene_id in targets) {
    for (type in c("LOO", "registered_cage_restriction")) {
        found <- subset(influence, feature_id == gene_id & kind == type)
        prior <- subset(archived_influence, feature_id == gene_id & kind == type)
        actual_values <- found[order(found$estimate), c("estimate", "CI95_low", "CI95_high", "p")]
        expected_values <- prior[order(prior$estimate), c("estimate", "lower_95", "upper_95", "p")]
        stopifnot(isTRUE(all.equal(as.matrix(actual_values), as.matrix(expected_values),
                                  tolerance = 1e-8, check.attributes = FALSE)))
    }
}
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
writeLines(c("PASS: matched RNA20 and protein24 identity checks, including 4 protein-only animals.",
             "PASS: original Figure 1 and Table 1/S2 model columns and testing denominators.",
             "PASS: Table S12 target and all-gene family values at numerical tolerance 1e-8.",
             "PASS: S5 paired leave-one-rat-out and registration cage sensitivity values."),
           file.path(out, "verification.txt"))
message("Core replay and comparison passed. Results written to ", out)
