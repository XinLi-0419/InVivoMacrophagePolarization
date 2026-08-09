#!/usr/bin/env Rscript

# Prepare branch-aware count matrices and metadata for SCENIC inference.
# The sampling step uses a fixed seed for reproducibility.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c("Seurat", "Matrix", "dplyr"))

branch_dir <- result_path("trajectory", "branch_deg_go")
out_dir <- make_output_dir("scenic", "input")
object <- readRDS(require_input(
  data_path("processed", "trajectory", "trajectory_object.rds"),
  "annotated trajectory object"
))
DefaultAssay(object) <- "RNA"

cell_types <- c("recMacs", "CD206lo IMs", "CD206hi IMs")
object <- subset(object, cells = colnames(object)[object$TrajectoryCellType %in% cell_types])
metadata <- object@meta.data

read_positive_genes <- function(path) {
  x <- read.csv(require_input(path, "branch gene-association table"), stringsAsFactors = FALSE)
  all_positive <- unique(x$Gene[x$q_value < 0.05 & x$cor > 0])
  top <- x %>%
    filter(q_value < 0.05, cor > 0) %>%
    arrange(desc(cor)) %>%
    pull(Gene) %>%
    unique() %>%
    head(500)
  list(all = all_positive, top = top)
}

positive_hi <- read_positive_genes(file.path(branch_dir, "DEG_CD206hi_IMs.csv"))
positive_lo <- read_positive_genes(file.path(branch_dir, "DEG_CD206lo_IMs.csv"))
tf_names <- scan(
  require_input(data_path("scenic", "reference", "mm_mgi_tfs.txt"), "mouse TF list"),
  what = character(),
  sep = "\n",
  quiet = TRUE
)

counts <- GetAssayData(object, assay = "RNA", layer = "counts")
expressed_genes <- rownames(counts)[rowSums(counts > 0) >= 150]
object <- FindVariableFeatures(
  object,
  assay = "RNA",
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)
variable_genes <- VariableFeatures(object)
expressed_tfs <- intersect(tf_names, expressed_genes)
branch_genes <- intersect(
  unique(c(positive_hi$top, positive_lo$top)),
  expressed_genes
)
variable_fill <- setdiff(
  intersect(variable_genes, expressed_genes),
  c(expressed_tfs, branch_genes)
)
genes_used <- sort(unique(c(expressed_tfs, branch_genes, head(variable_fill, 3500))))
counts_used <- counts[genes_used, , drop = FALSE]

sample_by_bins <- function(cells, pseudotime, n_bins = 10L, max_per_bin = 50L) {
  keep <- is.finite(pseudotime)
  cells <- cells[keep]
  pseudotime <- pseudotime[keep]
  if (!length(cells)) return(character())
  if (length(unique(pseudotime)) < 2L) {
    return(head(cells, min(length(cells), n_bins * max_per_bin)))
  }
  breaks <- unique(quantile(
    pseudotime,
    probs = seq(0, 1, length.out = n_bins + 1L),
    na.rm = TRUE
  ))
  if (length(breaks) < 2L) return(cells)
  bins <- cut(pseudotime, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  unlist(lapply(split(cells, bins), function(x) {
    if (length(x) <= max_per_bin) x else sample(x, max_per_bin)
  }), use.names = FALSE)
}

set.seed(1234)
recMacs_cells <- rownames(metadata)[metadata$TrajectoryCellType == "recMacs"]
recMacs_pt <- pmin(
  metadata[recMacs_cells, "pt_to_CD206lo"],
  metadata[recMacs_cells, "pt_to_CD206hi"],
  na.rm = TRUE
)
lo_cells <- rownames(metadata)[metadata$TrajectoryCellType == "CD206lo IMs"]
hi_cells <- rownames(metadata)[metadata$TrajectoryCellType == "CD206hi IMs"]
inference_cells <- unique(c(
  sample_by_bins(recMacs_cells, recMacs_pt),
  sample_by_bins(lo_cells, metadata[lo_cells, "pt_to_CD206lo"]),
  sample_by_bins(hi_cells, metadata[hi_cells, "pt_to_CD206hi"])
))
inference_cells <- inference_cells[inference_cells %in% colnames(counts_used)]
counts_inference <- counts_used[, inference_cells, drop = FALSE]

metadata_export <- data.frame(
  cell = rownames(metadata),
  metadata[, c(
    "TrajectoryCellType", "BranchDest", "pt_to_CD206lo", "pt_to_CD206hi",
    "orig.ident"
  ), drop = FALSE],
  stringsAsFactors = FALSE
)
write.csv(metadata_export, file.path(out_dir, "branch_metadata.csv"), row.names = FALSE)
write.csv(
  metadata_export[match(inference_cells, metadata_export$cell), , drop = FALSE],
  file.path(out_dir, "inference_metadata.csv"),
  row.names = FALSE
)
write.csv(data.frame(gene = genes_used), file.path(out_dir, "genes_used.csv"), row.names = FALSE)
write.csv(data.frame(cell = colnames(counts_used)), file.path(out_dir, "all_cells.csv"), row.names = FALSE)
write.csv(data.frame(cell = inference_cells), file.path(out_dir, "inference_cells.csv"), row.names = FALSE)
write.csv(
  data.frame(tf = intersect(tf_names, genes_used)),
  file.path(out_dir, "tfs_used.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(gene = positive_lo$all),
  file.path(out_dir, "branch_positive_genes_CD206lo.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(gene = positive_hi$all),
  file.path(out_dir, "branch_positive_genes_CD206hi.csv"),
  row.names = FALSE
)
writeMM(counts_used, file.path(out_dir, "rna_counts_all_cells.mtx"))
writeMM(counts_inference, file.path(out_dir, "rna_counts_inference.mtx"))
write.csv(
  data.frame(
    n_cells_full = ncol(counts_used),
    n_cells_inference = ncol(counts_inference),
    n_genes = nrow(counts_used),
    n_recMacs = sum(metadata$TrajectoryCellType == "recMacs"),
    n_CD206lo = sum(metadata$TrajectoryCellType == "CD206lo IMs"),
    n_CD206hi = sum(metadata$TrajectoryCellType == "CD206hi IMs"),
    stringsAsFactors = FALSE
  ),
  file.path(out_dir, "input_summary.csv"),
  row.names = FALSE
)

message(
  "Prepared SCENIC input with ", nrow(counts_used), " genes, ",
  ncol(counts_used), " full cells, and ", ncol(counts_inference), " inference cells."
)
