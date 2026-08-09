# recMacs condition-specific expression analysis for Xenium data.
# The workflow uses raw cell-feature matrices, per-cell 10,000-count
# normalization, log1p transformation, equal-replicate condition summaries,
# a specificity score, and a top-five rule.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c("data.table", "Matrix"))
options(stringsAsFactors = FALSE)

analysis_cells_path <- data_path(
  "processed", "xenium", "analysis_cells.csv.gz"
)
output_dir <- make_output_dir(
  "xenium", "expression", "recMacs_condition_specific"
)

samples <- c("T1_1", "T1_2", "T2_1", "T2_2", "T3_1", "T3_2", "T4_1", "T4_2")
condition_levels <- c("T1", "T2", "T3", "T4")
raw_directories <- stats::setNames(
  file.path(data_path("xenium", "raw"), samples),
  samples
)

analysis_cells <- data.table::fread(
  require_input(analysis_cells_path, "Xenium analysis-cell table"),
  select = c("cell", "sample_name", "condition", "Cell.Subtypes")
)
if (anyDuplicated(analysis_cells[, .(sample_name, cell)])) {
  stop("The Xenium analysis-cell table contains duplicate sample/cell rows.")
}
sample_information <- unique(analysis_cells[, .(sample_name, condition)])
if (sample_information[, .N, by = sample_name][, any(N != 1L)]) {
  stop("Each Xenium sample must map to exactly one condition.")
}
if (!setequal(sample_information$sample_name, samples)) {
  stop("The Xenium sample identifiers do not match the eight samples used in the analysis.")
}

read_xenium_matrix <- function(raw_directory) {
  matrix_path <- require_input(
    file.path(raw_directory, "cell_feature_matrix", "matrix.mtx.gz"),
    "Xenium count matrix"
  )
  features_path <- require_input(
    file.path(raw_directory, "cell_feature_matrix", "features.tsv.gz"),
    "Xenium feature table"
  )
  barcodes_path <- require_input(
    file.path(raw_directory, "cell_feature_matrix", "barcodes.tsv.gz"),
    "Xenium barcode table"
  )

  count_matrix <- Matrix::readMM(matrix_path)
  features <- data.table::fread(features_path, header = FALSE)
  barcodes <- data.table::fread(barcodes_path, header = FALSE)
  gene_column <- if (ncol(features) >= 2L) 2L else 1L
  rownames(count_matrix) <- make.unique(as.character(features[[gene_column]]))
  colnames(count_matrix) <- as.character(barcodes[[1L]])
  count_matrix
}

read_recMacs <- function(sample_id) {
  analysis_cells[
    sample_name == sample_id & Cell.Subtypes == "recMacs",
    .(cell, condition)
  ]
}

summarize_sample <- function(sample_id) {
  message("Processing strict recMacs: ", sample_id)
  recMacs <- read_recMacs(sample_id)
  if (!nrow(recMacs)) stop("No strict recMacs cells were found in ", sample_id)
  if (data.table::uniqueN(recMacs$condition) != 1L) {
    stop("The strict recMacs cells do not have one condition in ", sample_id)
  }

  count_matrix <- read_xenium_matrix(unname(raw_directories[[sample_id]]))
  matrix_index <- match(recMacs$cell, colnames(count_matrix))
  matrix_index <- matrix_index[!is.na(matrix_index)]
  if (!length(matrix_index)) {
    stop("No strict recMacs cells matched the raw Xenium matrix in ", sample_id)
  }

  recMacs_matrix <- count_matrix[, matrix_index, drop = FALSE]
  cell_totals <- Matrix::colSums(recMacs_matrix)
  cell_totals[cell_totals <= 0] <- 1
  normalized <- t(t(recMacs_matrix) / cell_totals * 10000)
  log_normalized <- log1p(normalized)

  data.table::data.table(
    sample_name = sample_id,
    condition = as.character(unique(recMacs$condition)),
    gene = rownames(recMacs_matrix),
    average_expression = Matrix::rowMeans(log_normalized),
    percent_expressing = Matrix::rowMeans(recMacs_matrix > 0) * 100,
    n_recMacs = ncol(recMacs_matrix)
  )
}

sample_summary <- data.table::rbindlist(lapply(samples, summarize_sample))

# Replicate means, rather than pooled cells, contribute equally to conditions.
condition_summary <- sample_summary[, .(
  average_expression = mean(average_expression),
  percent_expressing = mean(percent_expressing),
  replicate_sd_expression = stats::sd(average_expression),
  replicate_sd_percent = stats::sd(percent_expressing),
  n_replicates = .N,
  recMacs_cells = paste(
    paste(sample_name, n_recMacs, sep = "="),
    collapse = ";"
  )
), by = .(condition, gene)]

if (any(condition_summary$n_replicates != 2L)) {
  stop("Every condition/gene summary must contain two replicates.")
}

expression_wide <- data.table::dcast(
  condition_summary,
  gene ~ condition,
  value.var = "average_expression"
)
percent_wide <- data.table::dcast(
  condition_summary,
  gene ~ condition,
  value.var = "percent_expressing"
)
data.table::setnames(
  percent_wide,
  condition_levels,
  paste0("Pct_", condition_levels)
)
specificity <- merge(expression_wide, percent_wide, by = "gene")

specificity_long <- data.table::rbindlist(lapply(
  condition_levels,
  function(target_condition) {
    other_conditions <- setdiff(condition_levels, target_condition)
    target_expression <- specificity[[target_condition]]
    other_expression <- do.call(
      pmax,
      c(specificity[, ..other_conditions], list(na.rm = TRUE))
    )
    target_percent <- specificity[[paste0("Pct_", target_condition)]]
    other_percent_columns <- paste0("Pct_", other_conditions)
    other_percent <- do.call(
      pmax,
      c(specificity[, ..other_percent_columns], list(na.rm = TRUE))
    )
    data.table::data.table(
      gene = specificity$gene,
      target_condition = target_condition,
      target_expression = target_expression,
      highest_other_expression = other_expression,
      expression_advantage = target_expression - other_expression,
      target_percent_expressing = target_percent,
      highest_other_percent = other_percent,
      percent_advantage = target_percent - other_percent
    )
  }
))

# A gene is assigned only to the condition with maximal mean expression.
specificity_long[, maximum_expression := max(target_expression), by = gene]
specificity_long <- specificity_long[
  abs(target_expression - maximum_expression) < 1e-12 &
    target_percent_expressing >= 5 &
    expression_advantage > 0
]
data.table::setorder(
  specificity_long,
  target_condition,
  -expression_advantage,
  -target_expression,
  -target_percent_expressing,
  gene
)

selected_genes <- specificity_long[, head(.SD, 5L), by = target_condition]
if (
  any(selected_genes[, .N, by = target_condition]$N != 5L) ||
    nrow(selected_genes) != 20L
) {
  stop("Could not select exactly five unique genes for every condition.")
}
selected_genes[, rank_within_condition := seq_len(.N), by = target_condition]

selected_expression <- condition_summary[gene %chin% selected_genes$gene]
selected_expression <- merge(
  selected_expression,
  selected_genes[, .(
    gene,
    selected_for = target_condition,
    rank_within_condition,
    expression_advantage,
    percent_advantage
  )],
  by = "gene",
  all.x = TRUE
)

data.table::fwrite(
  sample_summary,
  file.path(output_dir, "recMacs_expression_by_sample.csv.gz"),
  compress = "gzip"
)
data.table::fwrite(
  condition_summary,
  file.path(output_dir, "recMacs_expression_by_condition.csv.gz"),
  compress = "gzip"
)
data.table::fwrite(
  specificity_long,
  file.path(output_dir, "condition_specific_gene_scores.csv")
)
data.table::fwrite(
  selected_genes,
  file.path(output_dir, "condition_specific_top_five_genes.csv")
)
data.table::fwrite(
  selected_expression,
  file.path(output_dir, "condition_specific_top_five_expression.csv")
)
