#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- normalizePath(args[1L], mustWork = TRUE)
if (!dir.exists(args[2L])) dir.create(args[2L], recursive = TRUE)
out <- normalizePath(args[2L], mustWork = TRUE)
suppressPackageStartupMessages(library(edgeR))
count_file <- file.path(root, "lung_counts.tsv.gz")
meta_file <- file.path(root, "libraries.csv")
counts <- as.matrix(read.delim(count_file, row.names = 1L, check.names = FALSE))
meta <- read.csv(meta_file)
stopifnot(ncol(counts) == 24L, nrow(counts) == 25859L, !anyDuplicated(meta$Name), !anyDuplicated(meta$GSM),
          setequal(colnames(counts), meta$Name), all(meta$Tissue == "LUN"), all(counts >= 0), all(counts == round(counts)))
meta <- meta[match(colnames(counts), meta$Name), ]
levels <- c("F.Sed.ZT4", "F.RW.ZT4", "M.Sed.ZT4", "M.RW.ZT4",
            "F.Sed.ZT16", "F.RW.ZT16", "M.Sed.ZT16", "M.RW.ZT16")
group <- factor(paste(meta$Sex, meta$Group, meta$ZT, sep = "."), levels)
stopifnot(!anyNA(group), all(table(group) == 3L))
design <- model.matrix(~ 0 + group)
colnames(design) <- levels
dge <- DGEList(counts)
expressed <- rowSums(cpm(dge) >= 1) >= 3L
factors <- calcNormFactors(dge[expressed, , keep.lib.sizes = TRUE], method = "TMM")$samples$norm.factors
dge$samples$norm.factors <- factors
expression <- cpm(dge, log = TRUE, prior.count = 0.5)
mapping <- read.delim(file.path(root, "mouse_orthologs.tsv"), colClasses = "character", check.names = FALSE)
mapping$used <- mapping$mapping_status == "unique" & rownames(counts)[match(mapping$mouse_ensembl, rownames(counts))] %in% rownames(counts)[expressed]
stopifnot(sum(mapping$outcome == "PI") == 63L, sum(mapping$outcome == "PI" & mapping$used) == 62L,
          all(mapping$used[mapping$outcome != "PI"]), !anyDuplicated(mapping$mouse_ensembl[mapping$used]))
pi_mat <- expression[mapping$mouse_ensembl[mapping$outcome == "PI" & mapping$used], , drop = FALSE]
gene_values <- expression[mapping$mouse_ensembl[mapping$outcome != "PI"], , drop = FALSE]
rownames(gene_values) <- mapping$outcome[mapping$outcome != "PI"]
pi_z <- scale(t(pi_mat))
stopifnot(identical(rownames(pi_z), meta$Name), nrow(pi_z) == nrow(meta),
          max(abs(colMeans(pi_z))) < 1e-10, max(abs(apply(pi_z, 2, sd) - 1)) < 1e-10)
pi_scores <- rowMeans(pi_z)
stopifnot(identical(names(pi_scores), colnames(gene_values)), sd(pi_scores) > 1e-8)
outcomes <- rbind(gene_values, PI = pi_scores)
write.table(mapping, file.path(out, "mouse_mapping_and_eligibility.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(cbind(meta, library_size = colSums(counts), tmm = factors, t(outcomes)), file.path(out, "mouse_scores.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
phase4 <- c(-.5, .5, -.5, .5, 0, 0, 0, 0)
phase16 <- c(0, 0, 0, 0, -.5, .5, -.5, .5)
contrasts <- rbind(equal_sex_phase = (phase4 + phase16)/2, ZT4 = phase4,
                   ZT16 = phase16, ZT16_minus_ZT4 = phase16 - phase4)
df <- nrow(design) - qr(design)$rank
bread <- solve(crossprod(design))
h <- rowSums((design %*% bread) * design)
results <- lapply(rownames(outcomes), function(outcome) {
    y <- outcomes[outcome, ]
    fit <- lm.fit(design, y)
    score <- design * (fit$residuals / (1 - h))
    vc <- bread %*% crossprod(score) %*% bread
    estimate <- as.vector(contrasts %*% fit$coefficients)
    se <- sqrt(diag(contrasts %*% vc %*% t(contrasts)))
    data.frame(outcome, contrast = rownames(contrasts), estimate, low95 = estimate - qt(.975, df) * se,
               high95 = estimate + qt(.975, df) * se, df, libraries = nrow(meta))
})
tab <- do.call(rbind, results)
rownames(tab) <- NULL
expected <- read.delim(file.path(root, "expected_contrasts.tsv"))
stopifnot(identical(tab$outcome, expected$outcome), identical(tab$contrast, expected$contrast),
          isTRUE(all.equal(tab, expected, tolerance = 1e-9)))
write.table(tab, file.path(out, "mouse_wheel_contrasts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
message("PASS. Recreated all 12 estimates and pointwise 95% intervals in Supplement Table S1.")
writeLines(c(capture.output(sessionInfo()), paste("TMM eligible features", sum(expressed))),
           file.path(out, "mouse_session.txt"))
