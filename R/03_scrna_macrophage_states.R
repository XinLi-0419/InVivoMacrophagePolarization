# Macrophage state signatures, cytokine summaries, and pathway scoring.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c(
  "AnnotationDbi", "dplyr", "Matrix", "org.Mm.eg.db", "Seurat", "UCell"
))

state_dir <- make_output_dir("scrna", "macrophage_states")
mMo_sketch <- readRDS(require_input(
  data_path("processed", "scrna", "mmo_sketch_annotated.rds"),
  "annotated sketch object"
))
Seurat::DefaultAssay(mMo_sketch) <- "sketch"

control_degs <- readRDS(require_input(
  data_path("processed", "scrna", "control_condition_degs_filtered.rds"),
  "filtered control-series DEG tables"
))
disease_degs <- readRDS(require_input(
  data_path("processed", "scrna", "disease_condition_degs_filtered.rds"),
  "filtered disease-series DEG tables"
))
signature_genes <- readRDS(require_input(
  data_path("processed", "scrna", "m1_m2_signature_genes.rds"),
  "named M1/M2 signature vector"
))
if (!is.character(signature_genes) || is.null(names(signature_genes)) ||
    !setequal(unique(names(signature_genes)), c("M1.Markers", "M2.Markers"))) {
  stop(
    "m1_m2_signature_genes.rds must be a named character vector with ",
    "M1.Markers and M2.Markers groups.",
    call. = FALSE
  )
}
signature_genes <- signature_genes[!duplicated(signature_genes)]
signature_genes <- signature_genes[
  signature_genes %in% rownames(mMo_sketch[["sketch"]]$scale.data)
]

# M1/M2 module scores and specificity relative to the other disease stages.
module_gene_sets <- split(as.vector(signature_genes), names(signature_genes))
mMo_sketch <- Seurat::AddModuleScore(
  mMo_sketch,
  features = module_gene_sets,
  name = c("M1", "M2")
)
analysis_stage <- factor(
  gsub("CT|DT", "", as.character(mMo_sketch$orig.condition)),
  levels = c("WT", 1:4)
)
specificity_cell_types <- c(
  "ncMo", "infMo", "cMo", "recMacs", "CD206lo IMs", "CD206hi IMs",
  "moMac1", "moMac2", "AMs"
)
score_table <- mMo_sketch@meta.data |>
  dplyr::select(Cell.Types, M11, M22) |>
  dplyr::mutate(analysis_stage = analysis_stage) |>
  dplyr::filter(Cell.Types %in% specificity_cell_types) |>
  dplyr::mutate(analysis_stage = droplevels(analysis_stage))
specificity_summary <- function(values, focus) {
  focus_values <- values[focus]
  other_values <- values[!focus]
  n_focus <- sum(focus)
  n_other <- sum(!focus)
  mean_focus <- mean(focus_values, na.rm = TRUE)
  mean_other <- mean(other_values, na.rm = TRUE)
  sd_focus <- stats::sd(focus_values, na.rm = TRUE)
  sd_other <- stats::sd(other_values, na.rm = TRUE)
  data.frame(
    MeanDifference = mean_focus - mean_other,
    StandardError = sqrt(sd_focus^2 / n_focus + sd_other^2 / n_other),
    FocusCells = n_focus,
    OtherCells = n_other
  )
}
m1_specificity <- score_table |>
  dplyr::group_by(Cell.Types) |>
  dplyr::reframe(
    specificity_summary(M11, analysis_stage == "1") |>
      dplyr::mutate(Score = "M11")
  )
m2_specificity <- score_table |>
  dplyr::group_by(Cell.Types) |>
  dplyr::reframe(
    specificity_summary(M22, analysis_stage == "2") |>
      dplyr::mutate(Score = "M22")
  )
specificity_data <- dplyr::bind_rows(m1_specificity, m2_specificity) |>
  dplyr::mutate(
    ConfidenceLower = MeanDifference - 1.96 * StandardError,
    ConfidenceUpper = MeanDifference + 1.96 * StandardError
  )

# CT/DT DEG intersections.
intersection_cell_types <- c(
  "infMo", "cMo", "recMacs", "CD206lo IMs", "CD206hi IMs",
  "moMac1", "AMs"
)
deg_intersections <- stats::setNames(vector("list", 4), paste0("Type", 1:4))
for (index in seq_len(4)) {
  deg_intersections[[index]] <- stats::setNames(
    lapply(intersection_cell_types, function(cell_type) {
      control_genes <- get_deg_genes(
        control_degs,
        paste0("CT", index),
        cell_type
      )
      disease_genes <- get_deg_genes(
        disease_degs,
        paste0("DT", index),
        cell_type
      )
      intersect(control_genes, disease_genes)
    }),
    intersection_cell_types
  )
}

# Temporary macrophage grouping used for cytokine and pathway summaries.
macrophage_group <- as.character(mMo_sketch$Cell.Types)
macrophage_group[
  mMo_sketch$Cell.Types %in% c("CD206lo IMs", "CD206hi IMs")
] <- "IMs"
macrophage_groups <- c("recMacs", "IMs", "AMs")
keep_macrophages <- macrophage_group %in% macrophage_groups
obj <- mMo_sketch[, keep_macrophages]
obj$Condition_CellType <- paste0(
  obj$orig.condition,
  "_",
  macrophage_group[keep_macrophages]
)

# GO-annotated chemokine ligands by condition and macrophage group.
chemokine_ligands <- unique(AnnotationDbi::select(
  org.Mm.eg.db,
  keys = "GO:0008009",
  columns = "SYMBOL",
  keytype = "GOALL"
)$SYMBOL)
chemokines_detected <- intersect(chemokine_ligands, rownames(obj))
chemokine_average <- Seurat::AverageExpression(
  obj,
  features = chemokines_detected,
  group.by = "Condition_CellType",
  assays = Seurat::DefaultAssay(obj),
  slot = "data",
  return.seurat = FALSE
)[[Seurat::DefaultAssay(obj)]]

# Canonical cytokine sets and their average/detection summaries.
Type1 <- c("Il1a", "Il1b", "Il6", "Tnf", "Il12a", "Il12b", "Il23a", "Il27", "Ifnb1")
Type2 <- c("Il10", "Tgfb1", "Il1rn", "Pdgfa", "Pdgfb", "Vegfa")
Type3 <- c("Il1a", "Il1b", "Il6", "Tnf", "Il23a", "Csf3")
Type4 <- c("Il10", "Tgfb1", "Il1rn", "Ebi3")
cytokine_sets <- list(Type1 = Type1, Type2 = Type2, Type3 = Type3, Type4 = Type4)
cytokines_detected <- unlist(cytokine_sets, use.names = FALSE)
cytokines_detected <- cytokines_detected[!duplicated(cytokines_detected)]
cytokines_detected <- intersect(cytokines_detected, rownames(obj))
cytokine_average <- Seurat::AverageExpression(
  obj,
  features = cytokines_detected,
  group.by = "Condition_CellType",
  assays = Seurat::DefaultAssay(obj),
  slot = "data",
  return.seurat = FALSE
)[[Seurat::DefaultAssay(obj)]]
cytokine_expression <- Seurat::GetAssayData(
  obj,
  assay = Seurat::DefaultAssay(obj),
  layer = "data"
)[rownames(cytokine_average), , drop = FALSE]
cytokine_group <- factor(
  gsub("_", "-", obj$Condition_CellType),
  levels = colnames(cytokine_average)
)
cytokine_percent <- sapply(levels(cytokine_group), function(group) {
  cells <- colnames(obj)[cytokine_group == group]
  if (!length(cells)) {
    rep(NA_real_, nrow(cytokine_expression))
  } else {
    Matrix::rowMeans(cytokine_expression[, cells, drop = FALSE] > 0) * 100
  }
})
rownames(cytokine_percent) <- rownames(cytokine_average)
cytokine_expression_summary <- expand.grid(
  Gene = rownames(cytokine_average),
  Group = colnames(cytokine_average),
  stringsAsFactors = FALSE
)
cytokine_expression_summary$AverageExpression <- cytokine_average[
  cbind(cytokine_expression_summary$Gene, cytokine_expression_summary$Group)
]
cytokine_expression_summary$PercentExpressing <- cytokine_percent[
  cbind(cytokine_expression_summary$Gene, cytokine_expression_summary$Group)
]

cytokine_ligands <- unique(AnnotationDbi::select(
  org.Mm.eg.db,
  keys = "GO:0005125",
  columns = "SYMBOL",
  keytype = "GOALL"
)$SYMBOL)
other_cytokines <- setdiff(
  cytokine_ligands,
  union(chemokine_ligands, cytokines_detected)
)
other_cytokines <- intersect(other_cytokines, rownames(obj))
other_cytokine_average <- Seurat::AverageExpression(
  obj,
  features = other_cytokines,
  group.by = "Condition_CellType",
  assays = Seurat::DefaultAssay(obj),
  slot = "data",
  return.seurat = FALSE
)[[Seurat::DefaultAssay(obj)]]

# Pathway scores using the supplied ordered gene sets.
pathway_gene_sets <- readRDS(require_input(
  data_path("processed", "scrna", "pathway_gene_sets.rds"),
  "pathway gene-set input"
))
expected_pathway_names <- c(
  "negative regulation of inflammatory response_GO:0050728",
  "positive regulation of inflammatory response_GO:0050729",
  "wound healing_GO:0042060",
  "collagen metabolic process_GO:0032963",
  "extracellular matrix organization_GO:0030198",
  "metabolic process_GO:0008152",
  "oxidative phosphorylation_GO:0006119",
  "glycolytic process_GO:0006096",
  "fatty acid metabolic process_GO:0006631",
  "cholesterol metabolic process_GO:0008203",
  "reactive oxygen species metabolic process_GO:0072593",
  "cellular response to hypoxia_GO:0071456",
  "antigen processing and presentation_GO:0019882",
  "inhibitory checkpoint"
)
if (!is.list(pathway_gene_sets) ||
    length(pathway_gene_sets) != length(expected_pathway_names) ||
    !identical(names(pathway_gene_sets), expected_pathway_names)) {
  stop(
    "pathway_gene_sets.rds must contain the exact 14 named sets in the expected order.",
    call. = FALSE
  )
}
pathway_gene_sets <- lapply(pathway_gene_sets, function(genes) {
  intersect(as.character(genes), rownames(obj))
})
if (any(!lengths(pathway_gene_sets))) {
  stop("Every curated pathway must contain at least one detected gene.", call. = FALSE)
}

obj <- Seurat::AddModuleScore(
  obj,
  features = pathway_gene_sets,
  name = names(pathway_gene_sets)
)
for (pathway_name in names(pathway_gene_sets)) {
  escaped_name <- gsub(
    "([][{}()+*^$|\\\\?.])",
    "\\\\\\1",
    pathway_name
  )
  colnames(obj@meta.data) <- sub(
    paste0("^", escaped_name, "\\d+$"),
    pathway_name,
    colnames(obj@meta.data)
  )
}
pathway_score_data <- Seurat::FetchData(
  obj,
  vars = c("Condition_CellType", names(pathway_gene_sets))
)

# UCell scoring and glycolysis/OXPHOS correlation.
obj_ucell <- UCell::AddModuleScore_UCell(
  obj,
  features = pathway_gene_sets,
  slot = "data",
  maxRank = 10000
)
for (pathway_name in names(pathway_gene_sets)) {
  escaped_name <- gsub(
    "([][{}()+*^$|\\\\?.])",
    "\\\\\\1",
    pathway_name
  )
  colnames(obj_ucell@meta.data) <- sub(
    paste0("^", escaped_name, "\\d+_UCell$"),
    paste0(pathway_name, "_UCell"),
    colnames(obj_ucell@meta.data)
  )
}
glycolysis_pathway <- names(pathway_gene_sets)[
  grepl("GO:0006096$", names(pathway_gene_sets))
]
oxphos_pathway <- names(pathway_gene_sets)[
  grepl("GO:0006119$", names(pathway_gene_sets))
]
if (length(glycolysis_pathway) != 1L || length(oxphos_pathway) != 1L) {
  stop(
    "The pathway input must contain one GO:0006096 and one GO:0006119 set.",
    call. = FALSE
  )
}
ucell_score_data <- Seurat::FetchData(
  obj_ucell,
  vars = c(
    "Condition_CellType",
    paste0(glycolysis_pathway, "_UCell"),
    paste0(oxphos_pathway, "_UCell")
  )
)
glycolysis_column <- paste0(glycolysis_pathway, "_UCell")
oxphos_column <- paste0(oxphos_pathway, "_UCell")
metabolic_score_correlation <- stats::cor.test(
  ucell_score_data[[glycolysis_column]],
  ucell_score_data[[oxphos_column]],
  method = "pearson"
)

saveRDS(
  list(
    m1_m2 = list(
      signatures = module_gene_sets,
      scores = score_table,
      specificity = specificity_data,
      deg_intersections = deg_intersections
    ),
    ligands = list(
      chemokine_average = chemokine_average,
      cytokines = cytokine_expression_summary,
      other_cytokine_average = other_cytokine_average
    ),
    pathways = list(
      module_scores = pathway_score_data,
      ucell_scores = ucell_score_data,
      glycolysis_oxphos_correlation = metabolic_score_correlation
    )
  ),
  file.path(state_dir, "macrophage_state_results.rds")
)
