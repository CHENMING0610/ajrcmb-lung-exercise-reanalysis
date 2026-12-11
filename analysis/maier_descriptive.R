args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript maier_descriptive.R COUNTS.xlsx|COUNTS.tsv.gz METADATA.csv.gz OUTPUT_DIRECTORY")
}
output <- args[[3]]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
metadata <- read.csv(args[[2]], colClasses = "character")
tissues <- c(Lung = "LUN", Heart = "HEA", Liver = "LIV")
metadata <- metadata[metadata$Tissue %in% tissues, ]
metadata <- metadata[order(match(metadata$Tissue, tissues), metadata$Name), ]
stopifnot(nrow(metadata) == 72L, !anyDuplicated(metadata$Name),
          all(table(metadata$Tissue, metadata$Sex, metadata$ZT, metadata$Group) == 3L),
          setequal(metadata$Group, c("RW", "Sed")))

if (endsWith(args[[1]], ".xlsx")) {
    headers <- names(readxl::read_xlsx(args[[1]], n_max = 1))
    stopifnot(all(metadata$Name %in% headers))
    column_types <- ifelse(headers %in% metadata$Name, "numeric", "skip")
    column_types[[1]] <- "text"
    counts <- readxl::read_xlsx(args[[1]], col_types = column_types)
    names(counts)[1] <- "feature_id"
    # Keep the complete gene background for the 72 selected libraries.
    connection <- gzfile(file.path(output, "maier_three_organ_counts.tsv.gz"), "wt")
    tryCatch(write.table(counts, connection, sep = "\t", quote = FALSE, row.names = FALSE),
             finally = close(connection))
} else {
    counts <- read.delim(args[[1]], check.names = FALSE)
}
stopifnot(all(metadata$Name %in% names(counts)))
features <- sub("\\.[0-9]+$", "", counts$feature_id)
target <- which(features == "ENSMUSG00000010663")
stopifnot(length(target) == 1L)

organ_estimates <- function(tissue) {
    meta <- metadata[metadata$Tissue == tissue, ]
    matrix <- as.matrix(counts[, meta$Name])
    stopifnot(all(is.finite(matrix)), all(matrix >= 0), all(matrix == round(matrix)))
    dge <- edgeR::DGEList(matrix)
    background <- rowSums(edgeR::cpm(dge) >= 1) >= 3L
    dge$samples$norm.factors <- edgeR::calcNormFactors(
        dge[background, , keep.lib.sizes = TRUE], method = "TMM"
    )$samples$norm.factors
    meta$value <- drop(edgeR::cpm(dge, log = TRUE, prior.count = 0.5)[target, ])
    cells <- aggregate(value ~ Sex + ZT + Group, meta, mean)
    wide <- reshape(cells, idvar = c("Sex", "ZT"), timevar = "Group", direction = "wide")
    estimates <- setNames(wide$value.RW - wide$value.Sed, paste(wide$Sex, wide$ZT, sep = "_"))
    strata <- c("F_ZT4", "F_ZT16", "M_ZT4", "M_ZT16")
    stopifnot(length(estimates) == 4L, setequal(names(estimates), strata))
    estimates[strata]
}

estimates <- do.call(cbind, lapply(tissues, organ_estimates))
estimates <- rbind(equal_sex_ZT = colMeans(estimates), estimates)
estimates <- cbind(estimates,
    Lung_minus_heart = estimates[, "Lung"] - estimates[, "Heart"],
    Lung_minus_liver = estimates[, "Lung"] - estimates[, "Liver"],
    Heart_minus_liver = estimates[, "Heart"] - estimates[, "Liver"],
    Lung_minus_comparators = estimates[, "Lung"] - rowMeans(estimates[, c("Heart", "Liver")]))
descriptive <- do.call(rbind, lapply(rownames(estimates), function(stratum) {
    data.frame(cohort = "Maier", stratum = stratum, endpoint = colnames(estimates),
               libraries_per_organ = if (stratum == "equal_sex_ZT") 24L else 6L,
               estimate = unname(estimates[stratum, ]),
               note = "Wheel access plus housing. Differences of tissue-wise point estimates. Animal linkage unresolved.")
}))
write.table(descriptive, file.path(output, "maier_descriptive.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(metadata, file.path(output, "maier_library_map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(descriptive[descriptive$stratum == "equal_sex_ZT", 3:5], row.names = FALSE)
