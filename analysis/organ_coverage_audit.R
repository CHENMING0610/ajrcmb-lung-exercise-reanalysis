args <- commandArgs(trailingOnly = TRUE)
input <- args[1]
outfile <- args[2]
load(file.path(input, "motrpac", "TRNSCRPT_META.rda"))
load(file.path(input, "motrpac", "PHENO.rda"))
motrpac <- subset(TRNSCRPT_META, Sample_category == "study" & Phase == "PASS1B-06")
pheno <- PHENO[match(motrpac$viallabel, PHENO$viallabel), ]
stopifnot(!anyNA(pheno$pid), all(motrpac$PID == pheno$pid))
keep <- pheno$key.sacrificetime == "8 weeks of training or control time (phase 1b)" &
    pheno$group %in% c("control", "8w")
motrpac <- data.frame(tissue = motrpac$Tissue[keep], animal = as.character(pheno$pid[keep]),
                     sex = pheno$sex[keep], arm = pheno$group[keep])
reds_dir <- file.path(input, "reds")
series <- readLines(gzfile(list.files(reds_dir, pattern = "series_matrix", full.names = TRUE)))
rows <- strsplit(gsub('"', "", grep("^!Sample_", series, value = TRUE), fixed = TRUE), "\t")
find <- function(field, starts = "") {
    hit <- vapply(rows, function(row) row[1L] == field && startsWith(row[2L], starts), logical(1))
    stopifnot(sum(hit) == 1L)
    rows[[which(hit)]][-1L]
}
sample_rows <- rows[vapply(rows, function(row)
    row[1L] == "!Sample_description" && grepl("^[0-9]+_", row[2L]), logical(1))]
stopifnot(length(sample_rows) == 1L)
lib <- sample_rows[[1L]][-1L]
count_header <- readLines(gzfile(list.files(reds_dir, pattern = "raw_counts", full.names = TRUE)), n = 1)
count_names <- strsplit(count_header, ",", fixed = TRUE)[[1L]][-(1:2)]
stopifnot(length(count_names) == 419L, !anyDuplicated(count_names),
          !anyDuplicated(lib), setequal(lib, sub("^X", "", count_names)))
reds <- data.frame(tissue = find("!Sample_source_name_ch1"),
                   animal = sub("_.*$", "", lib),
                   sex = sub("^Sex: ", "", find("!Sample_characteristics_ch1", "Sex: ")),
                   arm = sub("^treatment: ", "", find("!Sample_characteristics_ch1", "treatment: ")),
                   phase = sub("^zeitgeber time: ", "", find("!Sample_characteristics_ch1", "zeitgeber time: ")))
shared <- list(
    c("Lung", "Lung Powder", "Lung", "Retained"),
    c("Heart", "Heart Powder", "Heart", "Retained"),
    c("Liver", "Liver Powder", "Liver", "Retained"),
    c("Adrenal gland", "Adrenal Powder", "Adrenal gland", "REDs overlap restricted to female mice"),
    c("Brown adipose tissue", "Brown Adipose Powder", "Brown adipose tissue", "Incomplete REDs animal coverage"),
    c("Gastrocnemius", "Gastrocnemius Powder", "Gastrocnemius", "Incomplete REDs animal coverage"),
    c("Kidney", "Kidney Powder", "Kidney", "REDs overlap restricted to female mice"),
    c("Spleen", "Spleen Powder", "Spleen", "Incomplete REDs animal coverage"),
    c("Ovary", "Ovaries Powder", "Ovary", "Female-only by anatomy"),
    c("Testis", "Testes Powder", "Testis", "Male-only by anatomy")
)
matched_animals <- function(data, tissues) {
    Reduce(intersect, lapply(tissues, function(tissue) data$animal[data$tissue == tissue]))
}
rat_core <- matched_animals(motrpac, c("Lung Powder", "Heart Powder", "Liver Powder"))
mouse_core <- matched_animals(reds, c("Lung", "Heart", "Liver"))
animal_sex <- unique(reds[, c("animal", "sex", "arm", "phase")])
stopifnot(length(rat_core) == 20L, length(mouse_core) == 24L,
          !anyDuplicated(animal_sex$animal),
          all(with(subset(animal_sex, animal %in% mouse_core), table(sex, arm, phase)) == 3L))
count <- function(data, tissue, sex, ids = unique(data$animal)) {
    sum(data$tissue == tissue & data$sex == sex & data$animal %in% ids)
}
out <- do.call(rbind, lapply(shared, function(row) {
    c(row[1], count(motrpac, row[2], "female"), count(motrpac, row[2], "male"),
      count(reds, row[3], "female"), count(reds, row[3], "male"),
      count(reds, row[3], "female", mouse_core), count(reds, row[3], "male", mouse_core),
      row[4])
}))
colnames(out) <- c("Tissue", "MoTrPAC females", "MoTrPAC males", "REDs total females", "REDs total males", "REDs paired-core females",
                   "REDs paired-core males", "Disposition")
stopifnot(all(out[1:3, 2:5] == rep(c(10, 10, 12, 12), each = 3L)),
          !anyDuplicated(motrpac[, c("animal", "tissue")]),
          !anyDuplicated(reds[, c("animal", "tissue")]))
stopifnot(nrow(animal_sex) == 36L)
print(with(animal_sex, table(sex, arm)))
cat("REDs unique animal prefixes:", length(unique(reds$animal)), "\n")
write.table(out, outfile, quote = FALSE, sep = "\t", row.names = FALSE)
