# Reproduce the paired differential-expression step using the study helper.
# Run from the root of the extracted software directory.
if (!file.exists("R/00_helpers.R")) stop("Run from the directory containing R/ and demo/.")
if (!requireNamespace("dplyr", quietly = TRUE)) stop("Install dplyr as described in README.md.")
source("R/00_helpers.R")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(0L, 3L)) {
  stop("Supply either no arguments or two CSV paths followed by a new output directory.")
}
demo <- !length(args)
if (demo) args <- c("demo/input/controlled.csv", "demo/input/disease.csv", "demo/output")
read_deg <- function(path) {
  x <- read.csv(path, colClasses = c(gene = "character"), check.names = FALSE,
                stringsAsFactors = FALSE)
  required <- c("gene", "p_val_adj", "avg_log2FC")
  if (!all(required %in% names(x))) stop("Missing required columns in ", path)
  if (!nrow(x) || anyNA(x[required]) || any(!nzchar(trimws(x$gene))) ||
      anyDuplicated(x$gene) || !is.numeric(x$p_val_adj) || !is.numeric(x$avg_log2FC) ||
      any(!is.finite(x$avg_log2FC)) || any(x$p_val_adj < 0 | x$p_val_adj >= 1)) {
    stop("Use unique gene IDs, finite log2 fold changes and adjusted P values in [0, 1).")
  }
  x
}
controlled <- read_deg(args[1])
disease <- read_deg(args[2])
paired <- CombineDEG(controlled, disease, method_p = "stouffer")
selected <- with(paired, gene[p.1 < 0.05 & p.2 < 0.05 & fc.1 > 0.25 & fc.2 > 0.25])
if (demo) {
  stopifnot(identical(paired$gene, c("GeneA", "GeneB", "GeneE", "GeneF")),
            isTRUE(all.equal(paired$fc_comb[1:3], c(1.3, -0.9, 0.6))),
            identical(selected, c("GeneA", "GeneE")))
} else if (file.exists(args[3])) {
  stop("Choose a new output directory for your own data.")
}
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
write.csv(paired, file.path(args[3], "paired_genes.csv"), row.names = FALSE)
writeLines(selected, file.path(args[3], "enrichment_genes.txt"))
message(if (demo) "Demo passed. " else "Complete. ", nrow(paired),
        " concordant genes, ", length(selected), " enrichment candidates. Output in ", args[3])
