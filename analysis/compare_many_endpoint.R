args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
input <- args[1]
published_file <- args[2]
benchmark_file <- args[3]
outdir <- args[4]
output <- function(name) file.path(outdir, name)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)

phenotype <- get(load(file.path(input, "inputs/motrpac/PHENO.rda")))
raw <- get(load(file.path(input, "inputs/motrpac/TRNSCRPT_LUNG_RAW_COUNTS.rda")))
map <- read.delim(file.path(input, "results/library_map.tsv"), stringsAsFactors = FALSE)
map <- subset(map, cohort == "MoTrPAC" & tissue == "Lung")
pheno <- phenotype[match(map$sample_name, phenotype$viallabel), ]
stopifnot(nrow(map) == 20L, all(map$pid == pheno$pid),
          all(map$sex == pheno$sex), all(map$arm == pheno$group),
          !anyDuplicated(raw$feature_ID), all(table(map$arm, map$sex) == 5L))
counts <- as.matrix(raw[, as.character(map$sample_name), drop = FALSE])
rownames(counts) <- raw$feature_ID
library <- edgeR::DGEList(counts)
adequate <- rowSums(edgeR::cpm(library) >= 1) >= 3L
kept <- library[adequate, , keep.lib.sizes = TRUE]
library$samples$norm.factors <- edgeR::calcNormFactors(kept, method = "TMM")$samples$norm.factors
values <- edgeR::cpm(library, log = TRUE, prior.count = 0.5)
fads1_id <- "ENSRNOG00000020480"
stopifnot(isTRUE(all.equal(as.numeric(values[fads1_id, ]), map$tmm_log2cpm, tolerance = 1e-12)))
cell <- factor(paste(map$sex, map$arm, sep = "_"),
               levels = c("female_control", "female_8w", "male_control", "male_8w"))
x <- model.matrix(~ 0 + cell)
k <- cbind(Female = c(-1, 1, 0, 0), Male = c(0, 0, -1, 1),
           "Male minus female" = c(1, -1, -1, 1))
fit <- lm.fit(x, t(values))
coef <- t(fit$coefficients) %*% k
long <- do.call(rbind, lapply(colnames(k), function(label) {
    data.frame(rat_id = rownames(counts), sample_contrast = label, count_pass = adequate,
               reanalysis_logFC = coef[, label])
}))
published <- read.delim(published_file, stringsAsFactors = FALSE)
key <- c("rat_id", "sample_contrast")
multiplicity <- duplicated(published[key]) | duplicated(published[key], fromLast = TRUE)
stopifnot(!any(multiplicity & published$rat_id == fads1_id))
published_unique <- published[!multiplicity, , drop = FALSE]
benchmark <- read.delim(benchmark_file, stringsAsFactors = FALSE)
benchmark_ids <- unique(subset(benchmark, grepl("^Ensembl_", method) & scaling == "TMM" &
    status %in% c("background", "candidate"))$gene_id)
stopifnot(length(benchmark_ids) == 218L)
inventory <- merge(published_unique, long, by = key)
fads1 <- subset(inventory, rat_id == fads1_id)
stopifnot(nrow(fads1) == 3L)
fads_fit <- lm.fit(x, values[fads1_id, ])
inverse <- solve(crossprod(x))
leverage <- rowSums((x %*% inverse) * x)
adjusted <- fads_fit$residuals / (1 - leverage)
covariance <- inverse %*% crossprod(x * adjusted) %*% inverse
se <- sqrt(diag(t(k) %*% covariance %*% k))[fads1$sample_contrast]
fads1$reanalysis_low95 <- fads1$reanalysis_logFC - qt(.975, fads_fit$df.residual) * se
fads1$reanalysis_high95 <- fads1$reanalysis_logFC + qt(.975, fads_fit$df.residual) * se
fads1$reanalysis_nominal_p <- 2 * pt(-abs(fads1$reanalysis_logFC / se), fads_fit$df.residual)
write_tsv(fads1, output("many_fads1_contrasts.tsv"))

paired <- subset(inventory, is.finite(published_logFC) & is.finite(reanalysis_logFC))
paired$benchmark <- paired$rat_id %in% benchmark_ids
write_tsv(paired, output("many_stable_id_join.tsv"))
populations <- list("Lung CPM filter" = paired$count_pass,
                    "218 lipid benchmark" = paired$benchmark,
                    "All finite matched" = rep(TRUE, nrow(paired)))
summary <- do.call(rbind, lapply(names(populations), function(pop) {
    do.call(rbind, lapply(colnames(k), function(label) {
        d <- paired[populations[[pop]] & paired$sample_contrast == label, ]
        fit <- lm(reanalysis_logFC ~ published_logFC, data = d)
        nonzero <- with(d, published_logFC != 0 & reanalysis_logFC != 0)
        data.frame(population = pop, contrast = label, n = nrow(d),
                   slope_reanalysis_on_published = unname(coef(fit)[2]),
                   intercept = unname(coef(fit)[1]), r_squared = summary(fit)$r.squared,
                   spearman = with(d, cor(published_logFC, reanalysis_logFC, method = "spearman")),
                   median_abs_diff = with(d, median(abs(published_logFC - reanalysis_logFC))),
                   direction_agreement_n = with(d, sum(sign(published_logFC) == sign(reanalysis_logFC) & nonzero)),
                   direction_comparable_n = sum(nonzero))
    }))
}))
write_tsv(summary, output("many_pipeline_concordance.tsv"))
print(as.data.frame(table(published$sample_contrast, multiplicity)))
print(summary, row.names = FALSE)
print(fads1, row.names = FALSE)
