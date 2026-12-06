# Reduce the upstream public PHENO object to the sample identity and timing fields
# required for the replay. Run from the archive root after obtaining PHENO.rda at
# the pinned upstream URL and verifying its SHA-256 in references/source_manifest.tsv.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript --vanilla derive_phenotype.R RELEASED_PHENO_RDA NEW_TSV")
}
stopifnot(!file.exists(args[2L]))
storage <- new.env()
stopifnot(identical(load(args[1L], envir = storage), "PHENO"))
PHENO <- storage$PHENO
load("inputs/TRNSCRPT_META.rda", envir = storage)
transcript <- subset(storage$TRNSCRPT_META,
                     Tissue %in% c("Lung Powder", "Heart Powder") &
                     Phase == "PASS1B-06" & Sample_category == "study")
rna <- read.csv("inputs/rna20_design.csv", colClasses = "character")
protein <- read.delim("inputs/protein24_design.tsv", colClasses = "character")
vials <- c(as.character(transcript$viallabel[transcript$PID %in% rna$pid]), protein$viallabel)
fields <- c("pid", "viallabel", "registration.sex", "key.intervention", "key.sacrificetime",
            "calculated.variables.deathtime_after_train")
stopifnot(length(vials) == 64L, !anyDuplicated(vials), all(vials %in% PHENO$viallabel))
source <- PHENO[match(vials, PHENO$viallabel), fields]
source[] <- lapply(source, as.character)
stopifnot(identical(vials, source$viallabel))
write.table(source, file = args[2L], sep = "\t", quote = FALSE, row.names = FALSE)
