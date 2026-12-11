args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript pathway_scores.R REPLAY_DIRECTORY REACTOME_GMT OUTPUT_DIRECTORY")
}
root <- normalizePath(args[1], mustWork = TRUE)
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
baseline_file <- file.path(root, "benchmark", "run_background.R")
definitions <- readLines(baseline_file)
stop_at <- match('targets <- c("Fads1", "Cyp4b1")', definitions)
stopifnot(is.finite(stop_at))
data_env <- new.env()
data_env$commandArgs <- function(trailingOnly) c(
    root, file.path(root, "benchmark/inputs/historical_lipid308.tsv"),
    file.path(root, "benchmark/inputs/ensembl_rat_mouse.tsv"), out
)
eval(parse(text = definitions[seq_len(stop_at - 1L)]), envir = data_env)
pathway <- strsplit(readLines(args[2]), "\t", fixed = TRUE)[[1]]
stopifnot(pathway[1] == "R-RNO-191273")
pathway_ids <- unique(pathway[-(1:2)])
eligible <- subset(data_env$audit(data_env$primary), status == "background")
eligible$member <- eligible$gene_id %in% pathway_ids
stopifnot(nrow(eligible) == 218L, sum(eligible$member) >= 5L)
membership <- merge(data.frame(gene_id = pathway_ids),
                    eligible[c("gene_id", "gene_symbol", "mouse_id", "member")],
                    by = "gene_id", all.x = TRUE)
membership$included <- !is.na(membership$member)
membership$member <- NULL
write.table(membership, file.path(out, "cholesterol_membership.tsv"),
            row.names = FALSE, sep = "\t", quote = FALSE, na = "")

score <- function(cohort, ids, scale, centered) {
    x <- cohort$animal
    for (organ in data_env$organs) {
        z <- cohort$matrices[[organ]]$values[[scale]][ids, , drop = FALSE]
        x[[organ]] <- colMeans(z[eligible$member, , drop = FALSE])
        if (centered) {
            x[[organ]] <- x[[organ]] - colMeans(z[!eligible$member, , drop = FALSE])
        }
    }
    x
}

tables <- list()
all_scores <- list()
for (scale in c("TMM", "UQ")) {
    for (centered in c(FALSE, TRUE)) {
        score_type <- if (centered) "member minus nonmember" else "member mean"
        x <- score(data_env$rat, eligible$gene_id, scale, centered)
        y <- score(data_env$mouse, eligible$mouse_id, scale, centered)
        for (a in list(x, y)) {
            all_scores[[length(all_scores) + 1L]] <- cbind(scale, score_type, a)
        }
        one <- data_env$released$fit_endpoints(x, "rat_full")
        two <- data_env$released$fit_endpoints(y, "reds_main")
        var <- one$se^2 + two$se^2
        df <- var^2 / (one$se^4 / one$df + two$se^4 / two$df)
        est <- two$estimate - one$estimate
        margin <- qt(.975, df) * sqrt(var)
        combined <- data.frame(endpoint=one$endpoint, n=44L, estimate=est,
                               lower=est-margin, upper=est+margin, se=sqrt(var), df=df)
        for (i in seq_along(list(one, two, combined))) {
            report <- cbind(scale, score_type, study=c("MoTrPAC","REDs","REDs minus MoTrPAC")[i],
                            list(one,two,combined)[[i]])
            tables[[length(tables) + 1L]] <- report
        }
    }
}
write.table(do.call(rbind, all_scores), file.path(out, "cholesterol_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write.table(do.call(rbind, tables), file.path(out, "cholesterol_estimates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("PASS:", nrow(membership), "Reactome members,", sum(membership$included),
    "members represented among", nrow(eligible), "eligible lipid genes.\n")
