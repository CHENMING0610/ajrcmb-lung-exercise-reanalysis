#!/usr/bin/env Rscript
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 1L)
x <- read.delim(file.path(a[1], "mouse_scores.tsv"))
r <- read.delim(file.path(a[1], "mouse_wheel_contrasts.tsv"))
x$cell <- interaction(x$Sex, x$ZT, x$Group)
make_weights <- function(name, xs) {
    is_wheel <- ifelse(xs$Group == "RW", 1, -1)
    switch(name, equal_sex_phase = is_wheel / 4,
           ZT4 = is_wheel * (xs$ZT == "ZT4") / 2,
           ZT16 = is_wheel * (xs$ZT == "ZT16") / 2,
           ZT16_minus_ZT4 = is_wheel * ifelse(xs$ZT == "ZT16", .5, -.5))
}
cx <- x[!duplicated(x$cell), ]
for (i in seq_len(nrow(r))) {
    f <- lm(reformulate("cell", response = r$outcome[i]), data = x)
    matrix_for_cells <- model.matrix(~ cell, cx)
    l <- colSums(matrix_for_cells * make_weights(r$contrast[i], cx))
    b <- sum(l * coef(f))
    se <- sqrt(as.numeric(t(l) %*% sandwich::vcovHC(f, type = "HC3") %*% l))
    ci <- b + c(-1,1) * qt(.975, df.residual(f)) * se
    stopifnot(isTRUE(all.equal(c(b, ci), as.numeric(r[i,c("estimate","low95","high95")]), tolerance = 1e-11)))
}
cat("All 12 wheel-access estimates and working pointwise intervals reproduced with stats::lm and sandwich::vcovHC.\n")
