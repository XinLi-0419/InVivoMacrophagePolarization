# Differential expression, GO/GSEA enrichment, and expression-space summaries.
# The analysis begins with annotated Seurat objects and filtered DEG tables.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c(
  "dplyr", "fgsea", "igraph", "msigdbr",
  "org.Mm.eg.db", "pcaExplorer", "purrr", "Seurat", "tibble", "topGO"
))

de_dir <- make_output_dir("scrna", "differential_enrichment")
mMo <- readRDS(require_input(
  data_path("processed", "scrna", "mmo_full_annotated.rds"),
  "annotated full-cell object"
))
mMo_sketch <- readRDS(require_input(
  data_path("processed", "scrna", "mmo_sketch_annotated.rds"),
  "annotated sketch object"
))

# Condition-specific differential expression within each cell type.
Seurat::DefaultAssay(mMo) <- "RNA"
mMo <- SeuratObject::JoinLayers(mMo)
Seurat::Idents(mMo) <- "orig.condition"
cell_types <- names(table(mMo$Cell.Types.full))
comparison_conditions <- paste0(rep(c("CT", "DT"), each = 4), 1:4)
condition_vs_wt <- vector("list", length(comparison_conditions))
for (condition_index in seq_along(comparison_conditions)) {
  treatment_object <- mMo[
    ,
    mMo$orig.condition %in% c(comparison_conditions[condition_index], "WT")
  ]
  condition_vs_wt[[condition_index]] <- vector("list", length(cell_types))
  for (cell_index in seq_along(cell_types)) {
    cells <- colnames(treatment_object)[
      treatment_object$Cell.Types.full == cell_types[cell_index]
    ]
    if (!length(cells)) {
      condition_vs_wt[[condition_index]][[cell_index]] <- data.frame(
        p_val = numeric(), avg_log2FC = numeric(), pct.1 = numeric(),
        pct.2 = numeric(), p_val_adj = numeric()
      )
      next
    }
    cell_type_object <- treatment_object[
      ,
      treatment_object$Cell.Types.full == cell_types[cell_index]
    ]
    condition_vs_wt[[condition_index]][[cell_index]] <- FindMarkers.tryCatch(
      cell_type_object,
      ident.1 = comparison_conditions[condition_index],
      ident.2 = "WT",
      only.pos = TRUE,
      min.pct = 0.1,
      logfc.threshold = 0.25
    )
  }
  names(condition_vs_wt[[condition_index]]) <- cell_types
}
names(condition_vs_wt) <- comparison_conditions

# CT- and DT-series marker tests, nested by condition and cell type.
mMo_CT <- mMo[, grepl("CT", mMo$orig.condition)]
control_degs_by_cell_type <- vector("list", length(cell_types))
for (index in seq_along(cell_types)) {
  cell_type_object <- mMo_CT[, mMo_CT$Cell.Types.full == cell_types[index]]
  control_degs_by_cell_type[[index]] <- FindAllMarkers.tryCatch(
    cell_type_object,
    only.pos = TRUE,
    min.pct = 0.1,
    logfc.threshold = 0.25
  )
}
names(control_degs_by_cell_type) <- cell_types

mMo_DT <- mMo[, grepl("DT", mMo$orig.condition)]
disease_degs_by_cell_type <- vector("list", length(cell_types))
for (index in seq_along(cell_types)) {
  cell_type_object <- mMo_DT[, mMo_DT$Cell.Types.full == cell_types[index]]
  disease_degs_by_cell_type[[index]] <- FindAllMarkers.tryCatch(
    cell_type_object,
    only.pos = TRUE,
    min.pct = 0.1,
    logfc.threshold = 0.25
  )
}
names(disease_degs_by_cell_type) <- cell_types

control_split_by_cell_type <- vector("list", length(control_degs_by_cell_type))
for (index in seq_along(control_degs_by_cell_type)) {
  table_data <- control_degs_by_cell_type[[index]]
  if (nrow(table_data)) {
    control_split_by_cell_type[[index]] <- split(table_data, table_data$cluster)
  } else {
    control_split_by_cell_type[[index]] <- list()
  }
}
names(control_split_by_cell_type) <- cell_types
control_condition_degs <- lapply(paste0("CT", 1:4), function(condition) {
  lapply(control_split_by_cell_type, function(cell_type_list) {
    cell_type_list[[condition]]
  })
})
names(control_condition_degs) <- paste0("CT", 1:4)
for (index in seq_along(control_condition_degs)) {
  names(control_condition_degs[[index]]) <- cell_types
}

disease_split_by_cell_type <- vector("list", length(disease_degs_by_cell_type))
for (index in seq_along(disease_degs_by_cell_type)) {
  table_data <- disease_degs_by_cell_type[[index]]
  if (nrow(table_data)) {
    disease_split_by_cell_type[[index]] <- split(table_data, table_data$cluster)
  } else {
    disease_split_by_cell_type[[index]] <- list()
  }
}
names(disease_split_by_cell_type) <- cell_types
disease_condition_degs <- lapply(paste0("DT", 1:4), function(condition) {
  lapply(disease_split_by_cell_type, function(cell_type_list) {
    cell_type_list[[condition]]
  })
})
names(disease_condition_degs) <- paste0("DT", 1:4)
for (index in seq_along(disease_condition_degs)) {
  names(disease_condition_degs[[index]]) <- cell_types
}

saveRDS(
  list(
    condition_vs_wt = condition_vs_wt,
    control_condition_degs = control_condition_degs,
    disease_condition_degs = disease_condition_degs
  ),
  file.path(de_dir, "condition_differential_expression.rds")
)

# Filtered DEG tables used for paired CT/DT integration.
control_degs <- readRDS(require_input(
  data_path("processed", "scrna", "control_condition_degs_filtered.rds"),
  "filtered control-series DEG tables"
))
disease_degs <- readRDS(require_input(
  data_path("processed", "scrna", "disease_condition_degs_filtered.rds"),
  "filtered disease-series DEG tables"
))
background_genes <- rownames(mMo_sketch)

# Paired CT/DT recMacs DEG integration and broad biological-process enrichment.
recMacs_combined_degs <- stats::setNames(
  vector("list", 4),
  paste0("Type", 1:4)
)
recMacs_go_enrichment <- stats::setNames(
  vector("list", 4),
  paste0("Type", 1:4)
)
for (index in seq_len(4)) {
  control_table <- control_degs[[paste0("CT", index)]][["recMacs"]]
  disease_table <- disease_degs[[paste0("DT", index)]][["recMacs"]]
  if (!nrow(control_table) || !nrow(disease_table)) {
    recMacs_combined_degs[[index]] <- data.frame()
    recMacs_go_enrichment[[index]] <- data.frame()
    next
  }
  combined <- CombineDEG(
    control_table,
    disease_table,
    method_p = "stouffer"
  )
  recMacs_combined_degs[[index]] <- combined
  enrichment_genes <- combined |>
    dplyr::filter(p.1 < 0.05, p.2 < 0.05, fc.1 > 0.25, fc.2 > 0.25) |>
    dplyr::pull(gene)
  recMacs_go_enrichment[[index]] <- if (length(enrichment_genes)) {
    pcaExplorer::topGOtable(
      enrichment_genes,
      background_genes,
      mapping = "org.Mm.eg.db",
      ontology = "BP",
      topTablerows = 500
    )
  } else {
    data.frame()
  }
}

# Type1-Type4 recMacs fold changes and macrophage GSEA.
recMacs_cells <- as.character(mMo$Cell.Types.full) == "recMacs"
mMo_recMacs <- mMo[, recMacs_cells]
pooled_type <- factor(
  gsub("^(CT|DT)", "Type", as.character(mMo_recMacs$orig.condition)),
  levels = c("WT", paste0("Type", 1:4))
)
fold_changes <- stats::setNames(vector("list", 4), paste0("Type", 1:4))
for (type in names(fold_changes)) {
  mMo_recMacs$comparison <- ifelse(pooled_type == type, type, "Others")
  Seurat::Idents(mMo_recMacs) <- "comparison"
  fold_changes[[type]] <- Seurat::FoldChange(
    mMo_recMacs,
    ident.1 = type,
    ident.2 = "Others",
    assay = "RNA",
    slot = "data",
    pseudocount.use = 1
  )
}

mouse_c7 <- msigdbr::msigdbr(
  db_species = "HS",
  species = "Mus musculus",
  collection = "C7"
) |>
  dplyr::select(gs_name, gene_symbol) |>
  dplyr::distinct()
pathway_names <- c(
  GSE5099_M1 = "GSE5099_CLASSICAL_M1_VS_ALTERNATIVE_M2_MACROPHAGE_UP"
)
pathways <- lapply(pathway_names, function(pathway_name) {
  unique(mouse_c7$gene_symbol[mouse_c7$gs_name == pathway_name])
})

fgsea_tables <- stats::setNames(vector("list", 4), paste0("Type", 1:4))
rank_vectors <- stats::setNames(vector("list", 4), paste0("Type", 1:4))
for (type in names(fgsea_tables)) {
  rank_values <- fold_changes[[type]]$avg_log2FC
  names(rank_values) <- rownames(fold_changes[[type]])
  rank_values <- sort(rank_values[!is.na(rank_values)], decreasing = TRUE)
  rank_vectors[[type]] <- rank_values
  fgsea_tables[[type]] <- as.data.frame(fgsea::fgsea(
    pathways = pathways,
    stats = rank_values,
    minSize = 1,
    maxSize = 500,
    eps = 0,
    nPermSimple = 10000,
    scoreType = "std"
  ))
  fgsea_tables[[type]]$Group <- type
}

statistics_score_types <- c(
  Type1 = "pos", Type2 = "neg", Type3 = "neg", Type4 = "neg"
)
fgsea_statistics_tables <- stats::setNames(
  vector("list", 4),
  names(statistics_score_types)
)
for (type in names(fgsea_statistics_tables)) {
  fgsea_statistics_tables[[type]] <- as.data.frame(fgsea::fgsea(
    pathways = pathways,
    stats = rank_vectors[[type]],
    minSize = 1,
    maxSize = 500,
    eps = 0,
    nPermSimple = 10000,
    scoreType = statistics_score_types[[type]]
  ))
  fgsea_statistics_tables[[type]]$Group <- type
}
m1_gsea_statistics <- dplyr::bind_rows(lapply(
  fgsea_statistics_tables,
  function(table_data) {
    table_data[table_data$pathway == "GSE5099_M1", , drop = FALSE]
  }
))

# PCA of condition-by-cell-type average expression and variance-weighted
# distance to the centroid of each cell type.
Seurat::DefaultAssay(mMo_sketch) <- "sketch"
pca_cell_types <- c(
  "cMo", "AMs", "CD206lo IMs", "CD206hi IMs", "recMacs", "ncMo",
  "infMo", "moMac1", "moMac2"
)
macrophage_cells <- as.character(mMo_sketch$Cell.Types) %in% pca_cell_types
mMo_macrophages <- mMo_sketch[, macrophage_cells]
mMo_macrophages$CT_Cond <- paste(
  mMo_macrophages$Cell.Types,
  mMo_macrophages$orig.condition,
  sep = "_"
)
average_matrix <- Seurat::AverageExpression(
  mMo_macrophages,
  group.by = "CT_Cond",
  assays = "sketch",
  slot = "data"
)$sketch
analysis_matrix <- t(average_matrix)
gene_variance <- apply(analysis_matrix, 2, stats::var)
analysis_matrix <- analysis_matrix[, gene_variance > 0, drop = FALSE]
rownames(analysis_matrix) <- sub(
  "-(?=[^-]+$)",
  "_",
  rownames(analysis_matrix),
  perl = TRUE
)
group_parts <- do.call(
  rbind,
  strsplit(rownames(analysis_matrix), "_", fixed = TRUE)
)
group_metadata <- data.frame(
  Cell.Types = group_parts[, 1],
  Condition = group_parts[, 2],
  stringsAsFactors = FALSE,
  row.names = rownames(analysis_matrix)
)
pca_result <- stats::prcomp(analysis_matrix, scale. = TRUE)
variance_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2)
pca_data <- cbind(
  as.data.frame(pca_result$x[, 1:2, drop = FALSE]),
  group_metadata
)

top_k <- 3000
ranked_variance <- sort(gene_variance[gene_variance > 0], decreasing = TRUE)
top_genes <- names(ranked_variance)[
  seq_len(min(top_k, length(ranked_variance)))
]
top_gene_matrix <- analysis_matrix[, top_genes, drop = FALSE]
distance_pca <- stats::prcomp(top_gene_matrix, center = TRUE, scale. = TRUE)
scores <- distance_pca$x
weights <- distance_pca$sdev^2 / sum(distance_pca$sdev^2)
cell_type_indices <- split(
  seq_len(nrow(scores)),
  group_metadata$Cell.Types
)
distance_data <- dplyr::bind_rows(lapply(names(cell_type_indices), function(cell_type) {
  indices <- cell_type_indices[[cell_type]]
  cell_scores <- scores[indices, , drop = FALSE]
  centroid <- colMeans(cell_scores)
  distances <- apply(cell_scores, 1, function(values) {
    sqrt(sum(weights * (values - centroid)^2))
  })
  data.frame(
    Group = rownames(cell_scores),
    Cell.Types = cell_type,
    Condition = group_metadata[rownames(cell_scores), "Condition"],
    Distance = as.numeric(distances),
    stringsAsFactors = FALSE
  )
}))

# GO-term overlap graph and Louvain communities.
go_p_cutoff <- 0.01
go_top_n_per_type <- 300L
go_min_overlap <- 0.20
split_go_genes <- function(x) {
  if (is.null(x) || !length(x) || is.na(x)) x <- ""
  genes <- trimws(unlist(strsplit(x, "[,;/]")))
  unique(genes[nzchar(genes)])
}
safe_max <- function(x) {
  x <- x[is.finite(x) & !is.na(x)]
  if (length(x)) max(x) else NA_real_
}
required_go_columns <- c(
  "GO.ID", "Term", "p.value_elim", "Annotated", "Significant", "genes"
)
invalid_go_tables <- names(recMacs_go_enrichment)[!vapply(
  recMacs_go_enrichment,
  function(x) all(required_go_columns %in% colnames(x)),
  logical(1)
)]
if (length(invalid_go_tables)) {
  stop(
    "GO tables lack fields required for the overlap analysis: ",
    paste(invalid_go_tables, collapse = ", ")
  )
}
go_long <- purrr::imap_dfr(recMacs_go_enrichment, function(table_data, type) {
  table_data |>
    as.data.frame() |>
    dplyr::mutate(Type = type) |>
    dplyr::filter(!is.na(GO.ID), !is.na(Term)) |>
    dplyr::filter(!is.na(p.value_elim), p.value_elim <= go_p_cutoff) |>
    dplyr::mutate(
      ratio = Significant / pmax(Annotated, 1),
      gene_set = purrr::map(genes, split_go_genes)
    ) |>
    dplyr::arrange(p.value_elim, dplyr::desc(ratio)) |>
    dplyr::slice_head(n = go_top_n_per_type)
})
if (!nrow(go_long)) stop("No GO terms passed the filters.")
go_nodes <- go_long |>
  dplyr::group_by(GO.ID) |>
  dplyr::summarise(
    Term = dplyr::first(Term),
    genes_union = list(unique(unlist(gene_set))),
    ratio = max(ratio, na.rm = TRUE),
    p_min = min(p.value_elim, na.rm = TRUE),
    .groups = "drop"
  )
for (type in names(recMacs_go_enrichment)) {
  type_values <- go_long |>
    dplyr::filter(Type == type) |>
    dplyr::group_by(GO.ID) |>
    dplyr::summarise(
      present = as.integer(dplyr::n() > 0),
      ratio_type = safe_max(ratio),
      .groups = "drop"
    )
  go_nodes <- go_nodes |>
    dplyr::left_join(type_values, by = "GO.ID")
  go_nodes[[type]] <- dplyr::coalesce(go_nodes$present, 0L)
  go_nodes[[paste0("ratio_", type)]] <- go_nodes$ratio_type
  go_nodes$present <- NULL
  go_nodes$ratio_type <- NULL
}
node_pairs <- if (nrow(go_nodes) >= 2L) {
  utils::combn(seq_len(nrow(go_nodes)), 2, simplify = FALSE)
} else {
  list()
}
go_edges <- purrr::map_dfr(node_pairs, function(index) {
  first_genes <- go_nodes$genes_union[[index[[1]]]]
  second_genes <- go_nodes$genes_union[[index[[2]]]]
  shared <- length(intersect(first_genes, second_genes))
  if (!shared) return(NULL)
  overlap <- shared / min(length(first_genes), length(second_genes))
  if (!is.finite(overlap) || overlap < go_min_overlap) return(NULL)
  tibble::tibble(
    from = go_nodes$GO.ID[index[[1]]],
    to = go_nodes$GO.ID[index[[2]]],
    overlap = overlap,
    shared = shared
  )
})
go_vertices <- go_nodes |>
  dplyr::select(-genes_union) |>
  dplyr::rename(name = GO.ID)
if (nrow(go_edges)) {
  go_graph <- igraph::graph_from_data_frame(
    go_edges,
    vertices = go_vertices,
    directed = FALSE
  )
  igraph::E(go_graph)$weight <- go_edges$overlap
  go_communities <- igraph::cluster_louvain(
    go_graph,
    weights = igraph::E(go_graph)$weight
  )
  go_nodes$cluster <- go_communities$membership[
    match(go_nodes$GO.ID, names(go_communities$membership))
  ]
} else {
  go_graph <- igraph::make_empty_graph(n = nrow(go_vertices), directed = FALSE)
  igraph::V(go_graph)$name <- go_vertices$name
  go_nodes$cluster <- seq_len(nrow(go_nodes))
}

saveRDS(
  list(
    combined_degs = recMacs_combined_degs,
    go_enrichment = recMacs_go_enrichment,
    fold_changes = fold_changes,
    fgsea = fgsea_tables,
    m1_gsea_statistics = m1_gsea_statistics,
    pca = list(
      scores = pca_data,
      variance_explained = variance_explained,
      centroid_distance = distance_data
    ),
    go_overlap = list(nodes = go_nodes, edges = go_edges, graph = go_graph)
  ),
  file.path(de_dir, "differential_enrichment_results.rds")
)
