# Xenium composition, cellular-neighborhood, and nearest-distance analyses.
# The input is a per-cell table with cell labels and spatial-region assignments.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c("data.table", "Matrix", "RANN"))
options(stringsAsFactors = FALSE)

analysis_cells_path <- data_path(
  "processed", "xenium", "analysis_cells.csv.gz"
)
output_root <- make_output_dir("xenium", "spatial_statistics")

samples <- c("T1_1", "T1_2", "T2_1", "T2_2", "T3_1", "T3_2", "T4_1", "T4_2")
condition_levels <- c("T1", "T2", "T3", "T4")
clean_levels <- c(
  "Macrophages", "T cells", "B cells", "DCs", "pDCs", "Granulocytes",
  "NK", "NKT", "ILC", "Endo", "FB", "Epi"
)
immune_subtypes <- c(
  "AMs", "CD206hi IMs", "CD206lo IMs", "recMacs", "ncMo", "infMo",
  "DCs", "DC1", "DC2", "inf DC2", "mig DCs", "pDCs", "Neut",
  "Basophils", "Th1", "Th2", "Th17", "Treg", "Tfh", "T", "T4",
  "T8", "NKT", "NK", "ILC1", "ILC2", "ILC3", "GC.B", "B"
)
macrophage_states <- c("AMs", "CD206hi IMs", "CD206lo IMs", "recMacs")
t_cell_subtypes <- c("Th1", "Th2", "Th17", "Treg", "Tfh")
target_definitions <- list(
  Tcells = c("T", "T4", "T8", t_cell_subtypes),
  Bcells = c("GC.B", "B")
)

cells <- data.table::fread(
  require_input(analysis_cells_path, "Xenium analysis-cell table")
)
required_columns <- c(
  "cell", "sample_name", "condition", "x", "y", "Cell.Subtypes",
  "Clean.Cell.Types", "Analysis.Zone", "Inflammation.Zone"
)
missing_columns <- setdiff(required_columns, names(cells))
if (length(missing_columns)) {
  stop(
    "The Xenium analysis-cell table is missing: ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}
if (anyDuplicated(cells[, .(sample_name, cell)])) {
  stop("The Xenium analysis-cell table contains duplicate sample/cell rows.")
}
if (!setequal(unique(cells$sample_name), samples)) {
  stop("The Xenium sample identifiers do not match the eight samples used in the analysis.")
}

cells[, `:=`(
  sample_name = factor(as.character(sample_name), levels = samples),
  condition = factor(as.character(condition), levels = condition_levels)
)]


# Direct composition -------------------------------------------------------

make_composition <- function(per_cell, group_column, label_column) {
  required <- c("sample_name", "condition", label_column, group_column)
  missing <- setdiff(required, names(per_cell))
  if (length(missing)) {
    stop("Composition input lacks: ", paste(missing, collapse = ", "))
  }

  per_cell <- data.table::copy(per_cell)
  per_cell <- per_cell[
    !is.na(get(label_column)) & get(label_column) != "" &
      !is.na(get(group_column)) & get(group_column) != ""
  ]
  data.table::setnames(
    per_cell,
    c(label_column, group_column),
    c("cell_label", "analysis_group")
  )

  counts <- per_cell[, .(n_cells = .N), by = .(
    sample_name, condition, cell_label, analysis_group
  )]
  sample_information <- unique(per_cell[, .(sample_name, condition)])
  if (sample_information[, .N, by = sample_name][, any(N != 1L)]) {
    stop("Each Xenium sample must map to exactly one condition.")
  }
  sample_grid <- merge(
    data.table::CJ(
      sample_name = factor(samples, levels = samples),
      cell_label = sort(unique(counts$cell_label)),
      analysis_group = sort(unique(counts$analysis_group)),
      unique = TRUE
    ),
    sample_information,
    by = "sample_name",
    all.x = TRUE,
    sort = FALSE
  )
  counts <- merge(
    sample_grid,
    counts,
    by = c("sample_name", "condition", "cell_label", "analysis_group"),
    all.x = TRUE,
    sort = FALSE
  )
  counts[is.na(n_cells), n_cells := 0L]

  counts[, label_total := sum(n_cells), by = .(sample_name, cell_label)]
  counts[, percent_of_label := data.table::fifelse(
    label_total > 0,
    100 * n_cells / label_total,
    NA_real_
  )]
  counts[, group_total := sum(n_cells), by = .(sample_name, analysis_group)]
  counts[, percent_of_group := data.table::fifelse(
    group_total > 0,
    100 * n_cells / group_total,
    NA_real_
  )]

  condition_summary <- counts[, .(
    mean_n_cells = mean(n_cells),
    sd_n_cells = stats::sd(n_cells),
    se_n_cells = stats::sd(n_cells) / sqrt(.N),
    mean_percent_of_label = if (any(is.finite(percent_of_label))) {
      mean(percent_of_label, na.rm = TRUE)
    } else {
      NA_real_
    },
    sd_percent_of_label = stats::sd(percent_of_label, na.rm = TRUE),
    se_percent_of_label = stats::sd(percent_of_label, na.rm = TRUE) /
      sqrt(sum(is.finite(percent_of_label))),
    mean_percent_of_group = if (any(is.finite(percent_of_group))) {
      mean(percent_of_group, na.rm = TRUE)
    } else {
      NA_real_
    },
    sd_percent_of_group = stats::sd(percent_of_group, na.rm = TRUE),
    se_percent_of_group = stats::sd(percent_of_group, na.rm = TRUE) /
      sqrt(sum(is.finite(percent_of_group))),
    n_samples = .N
  ), by = .(condition, cell_label, analysis_group)]

  list(counts = counts, condition_summary = condition_summary)
}

write_composition <- function(result, stem, directory) {
  data.table::fwrite(
    result$counts,
    file.path(directory, paste0(stem, "_by_sample.csv"))
  )
  data.table::fwrite(
    result$condition_summary,
    file.path(directory, paste0(stem, "_by_condition.csv"))
  )
}

composition_output <- file.path(output_root, "composition")
dir.create(composition_output, recursive = TRUE, showWarnings = FALSE)

# Composition summaries using the supplied cell labels.
t_cells <- cells[Cell.Subtypes %chin% t_cell_subtypes]
t_cells[, analysis_compartment := "all_t_cells"]
write_composition(
  make_composition(t_cells, "analysis_compartment", "Cell.Subtypes"),
  "t_cell_subtypes",
  composition_output
)

immune_cells <- cells[Cell.Subtypes %chin% immune_subtypes]
write_composition(
  make_composition(immune_cells, "Analysis.Zone", "Cell.Subtypes"),
  "immune_by_structure_region",
  composition_output
)
write_composition(
  make_composition(immune_cells, "Inflammation.Zone", "Cell.Subtypes"),
  "immune_by_inflammation_region",
  composition_output
)
write_composition(
  make_composition(
    immune_cells[Cell.Subtypes %chin% macrophage_states],
    "Inflammation.Zone",
    "Cell.Subtypes"
  ),
  "macrophages_by_inflammation_region",
  composition_output
)

# Count CD206lo IMs in each observed sample-zone, including true zeros.
cd206lo_ratio <- cells[, .(
  n_cells = sum(Cell.Subtypes == "CD206lo IMs", na.rm = TRUE)
), by = .(sample_name, condition, Inflammation.Zone)]
# Keep all CD206lo IMs in the denominator, then report only named zones.
cd206lo_ratio[, total_cells := sum(n_cells), by = sample_name]
cd206lo_ratio <- cd206lo_ratio[
  !is.na(Inflammation.Zone) & nzchar(trimws(Inflammation.Zone))
]
cd206lo_ratio[, fraction := data.table::fifelse(
  total_cells > 0,
  n_cells / total_cells,
  NA_real_
)]
cd206lo_condition <- cd206lo_ratio[, .(
  mean_fraction = if (any(is.finite(fraction))) mean(fraction, na.rm = TRUE) else NA_real_,
  sd_fraction = stats::sd(fraction, na.rm = TRUE),
  se_fraction = stats::sd(fraction, na.rm = TRUE) /
    sqrt(sum(is.finite(fraction))),
  mean_n_cells = mean(n_cells),
  n_samples = sum(is.finite(fraction))
), by = .(condition, Inflammation.Zone)]
data.table::fwrite(
  cd206lo_ratio,
  file.path(composition_output, "cd206lo_inflammation_fraction_by_sample.csv")
)
data.table::fwrite(
  cd206lo_condition,
  file.path(composition_output, "cd206lo_inflammation_fraction_by_condition.csv")
)


# KNN-window/k-means cellular neighborhoods -------------------------------

n_neighbors <- 80L
n_neighborhoods <- 9L
training_maximum <- 600000L
chunk_size <- 50000L

make_window_frequency <- function(sample_cells) {
  coordinates <- as.matrix(sample_cells[, .(x, y)])
  labels <- match(sample_cells$Clean.Cell.Types, clean_levels)
  if (anyNA(labels)) {
    stop("Unmatched clean labels in ", unique(sample_cells$sample_name))
  }
  k_query <- min(n_neighbors + 1L, nrow(sample_cells))
  if (k_query <= 1L) stop("Too few cells for cellular-neighborhood analysis.")

  starts <- seq.int(1L, nrow(sample_cells), by = chunk_size)
  output <- matrix(
    0,
    nrow = nrow(sample_cells),
    ncol = length(clean_levels),
    dimnames = list(NULL, clean_levels)
  )
  for (start in starts) {
    end <- min(start + chunk_size - 1L, nrow(sample_cells))
    neighbors <- RANN::nn2(
      coordinates,
      coordinates[start:end, , drop = FALSE],
      k = k_query
    )$nn.idx[, -1L, drop = FALSE]
    neighbor_labels <- matrix(labels[neighbors], nrow = nrow(neighbors))
    count <- Matrix::sparseMatrix(
      i = rep(seq_len(nrow(neighbor_labels)), times = ncol(neighbor_labels)),
      j = as.vector(neighbor_labels),
      x = 1,
      dims = c(nrow(neighbor_labels), length(clean_levels))
    )
    output[start:end, ] <- as.matrix(count) / ncol(neighbor_labels)
  }
  output
}

clean_cells <- cells[
  Clean.Cell.Types %chin% clean_levels & is.finite(x) & is.finite(y)
]

window_list <- list()
cell_list <- list()
for (sample_id in samples) {
  message("Building 80-nearest-neighbor windows for ", sample_id)
  sample_cells <- clean_cells[sample_name == sample_id]
  data.table::setorder(sample_cells, cell)
  window_list[[sample_id]] <- make_window_frequency(sample_cells)
  cell_list[[sample_id]] <- sample_cells[, .(
    cell, sample_name, condition, Clean.Cell.Types
  )]
}
window_matrix <- do.call(rbind, window_list)
cell_information <- data.table::rbindlist(cell_list)

set.seed(0)
training_index <- sort(sample(
  seq_len(nrow(window_matrix)),
  min(training_maximum, nrow(window_matrix))
))
fit <- stats::kmeans(
  window_matrix[training_index, , drop = FALSE],
  centers = n_neighborhoods,
  iter.max = 100L,
  nstart = 20L,
  algorithm = "Hartigan-Wong"
)
centers <- fit$centers
rownames(centers) <- paste0("CN", seq_len(n_neighborhoods))
assignment <- integer(nrow(window_matrix))
for (start in seq.int(1L, nrow(window_matrix), by = chunk_size)) {
  end <- min(start + chunk_size - 1L, nrow(window_matrix))
  block <- window_matrix[start:end, , drop = FALSE]
  distance <- vapply(seq_len(n_neighborhoods), function(i) {
    rowSums((block - matrix(
      centers[i, ], nrow(block), ncol(block), byrow = TRUE
    ))^2)
  }, numeric(nrow(block)))
  assignment[start:end] <- max.col(-distance, ties.method = "first")
}
cell_information[, cellular_neighborhood := paste0("CN", assignment)]

counts_observed <- cell_information[, .(n_cells = .N), by = .(
  sample_name, condition, cellular_neighborhood, Clean.Cell.Types
)]
counts_grid <- data.table::CJ(
  sample_name = factor(samples, levels = samples),
  cellular_neighborhood = factor(
    paste0("CN", seq_len(n_neighborhoods)),
    levels = paste0("CN", seq_len(n_neighborhoods))
  ),
  Clean.Cell.Types = factor(clean_levels, levels = clean_levels),
  unique = TRUE
)
counts_grid[, condition := factor(
  as.character(cells$condition[match(sample_name, cells$sample_name)]),
  levels = condition_levels
)]
counts <- merge(
  counts_grid,
  counts_observed,
  by = c(
    "sample_name", "condition", "cellular_neighborhood", "Clean.Cell.Types"
  ),
  all.x = TRUE
)
counts[is.na(n_cells), n_cells := 0L]
counts[, neighborhood_total := sum(n_cells), by = .(
  sample_name, cellular_neighborhood
)]
counts[, sample_total := sum(n_cells), by = sample_name]
counts[, cell_type_total := sum(n_cells), by = .(
  sample_name, Clean.Cell.Types
)]
counts[, neighborhood_cell_type_fraction := n_cells / neighborhood_total]
counts[, sample_cell_type_fraction := cell_type_total / sample_total]
counts[, log2_enrichment := log2(
  (neighborhood_cell_type_fraction + 1e-9) /
    (sample_cell_type_fraction + 1e-9)
)]
enrichment <- counts[, .(
  mean_log2_enrichment = mean(log2_enrichment),
  mean_cell_type_fraction = mean(neighborhood_cell_type_fraction),
  mean_n_cells = mean(n_cells),
  n_samples = .N
), by = .(condition, cellular_neighborhood, Clean.Cell.Types)]

center_table <- data.table::as.data.table(
  centers, keep.rownames = "cellular_neighborhood"
)
center_table[, within_cluster_sum_of_squares := fit$withinss]

neighborhood_output <- file.path(output_root, "cellular_neighborhoods")
dir.create(neighborhood_output, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(
  cell_information,
  file.path(neighborhood_output, "cell_assignments.csv.gz"),
  compress = "gzip"
)
data.table::fwrite(
  counts,
  file.path(neighborhood_output, "cell_type_counts_and_enrichment_by_sample.csv.gz"),
  compress = "gzip"
)
data.table::fwrite(
  enrichment,
  file.path(neighborhood_output, "cell_type_enrichment_by_condition.csv")
)
data.table::fwrite(
  center_table,
  file.path(neighborhood_output, "kmeans_cluster_centers.csv")
)


# Nearest cell-type distances ---------------------------------------------

pairwise_by_sample <- data.table::rbindlist(lapply(samples, function(sample_id) {
  sample_cells <- clean_cells[sample_name == sample_id]
  coordinates <- as.matrix(sample_cells[, .(x, y)])
  data.table::rbindlist(lapply(clean_levels, function(target_type) {
    target <- sample_cells[Clean.Cell.Types == target_type]
    if (!nrow(target)) return(NULL)
    nearest <- RANN::nn2(
      as.matrix(target[, .(x, y)]),
      coordinates,
      k = 1L
    )$nn.dists[, 1L]
    data.table::data.table(
      sample_name = sample_id,
      condition = unique(sample_cells$condition),
      source_type = sample_cells$Clean.Cell.Types,
      target_type = target_type,
      distance_um = nearest
    )[, .(
      median_distance_um = stats::median(distance_um),
      mean_distance_um = mean(distance_um),
      n_source_cells = .N,
      n_target_cells = nrow(target)
    ), by = .(sample_name, condition, source_type, target_type)]
  }), use.names = TRUE, fill = TRUE)
}), use.names = TRUE, fill = TRUE)

pairwise_by_sample[
  source_type == target_type,
  `:=`(median_distance_um = NA_real_, mean_distance_um = NA_real_)
]
pairwise_by_condition <- pairwise_by_sample[, .(
  median_distance_um = mean(median_distance_um, na.rm = TRUE),
  mean_distance_um = mean(mean_distance_um, na.rm = TRUE),
  n_samples = .N
), by = .(condition, source_type, target_type)]

macrophage_distance <- data.table::rbindlist(lapply(samples, function(sample_id) {
  sample_cells <- cells[
    sample_name == sample_id & is.finite(x) & is.finite(y)
  ]
  macrophages <- sample_cells[Cell.Subtypes %chin% macrophage_states]
  data.table::rbindlist(lapply(names(target_definitions), function(target_name) {
    target <- sample_cells[Cell.Subtypes %chin% target_definitions[[target_name]]]
    output <- macrophages[, .(
      cell, sample_name, condition, x, y, Cell.Subtypes
    )]
    if (!nrow(target)) {
      output[, `:=`(
        target_group = target_name,
        nearest_target_distance_um = NA_real_,
        nearest_target_cell = NA_character_,
        n_target_cells_in_sample = 0L
      )]
      return(output)
    }
    nearest <- RANN::nn2(
      as.matrix(target[, .(x, y)]),
      as.matrix(macrophages[, .(x, y)]),
      k = 1L
    )
    output[, `:=`(
      target_group = target_name,
      nearest_target_distance_um = as.numeric(nearest$nn.dists[, 1L]),
      nearest_target_cell = target$cell[nearest$nn.idx[, 1L]],
      n_target_cells_in_sample = nrow(target)
    )]
    output
  }), use.names = TRUE, fill = TRUE)
}), use.names = TRUE, fill = TRUE)

macrophage_summary <- macrophage_distance[, .(
  n_macrophage_cells = .N,
  n_target_cells_in_sample = unique(n_target_cells_in_sample),
  median_distance_um = stats::median(
    nearest_target_distance_um,
    na.rm = TRUE
  ),
  mean_distance_um = mean(nearest_target_distance_um, na.rm = TRUE),
  q25_distance_um = stats::quantile(
    nearest_target_distance_um,
    0.25,
    na.rm = TRUE
  ),
  q75_distance_um = stats::quantile(
    nearest_target_distance_um,
    0.75,
    na.rm = TRUE
  )
), by = .(target_group, sample_name, condition, Cell.Subtypes)]

distance_output <- file.path(output_root, "nearest_cell_distance")
dir.create(distance_output, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(
  pairwise_by_sample,
  file.path(distance_output, "pairwise_cell_type_distance_by_sample.csv")
)
data.table::fwrite(
  pairwise_by_condition,
  file.path(distance_output, "pairwise_cell_type_distance_by_condition.csv")
)
data.table::fwrite(
  macrophage_distance,
  file.path(distance_output, "macrophage_to_t_b_distance_per_cell.csv.gz"),
  compress = "gzip"
)
data.table::fwrite(
  macrophage_summary,
  file.path(distance_output, "macrophage_to_t_b_distance_summary.csv")
)
