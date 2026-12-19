#!/usr/bin/env Rscript

# Construct integrated full and sketched Seurat objects from BPCells matrices.
# This upstream workflow stops before clustering and cell-type annotation.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c("BPCells", "Seurat"))

processing_dir <- make_output_dir("scrna", "processing")
raw_dir <- require_input(data_path("scrna", "raw"), "BPCells matrix directory")
metadata_file <- require_input(
  data_path("scrna", "sample_metadata.csv"),
  "scRNA sample metadata"
)

sample_metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
sample_metadata[] <- lapply(sample_metadata, function(column) {
  if (is.character(column)) gsub(" ", "", column) else column
})
qc_columns <- c(
  "nCount_RNA_max", "nFeature_RNA_min", "nFeature_RNA_max", "percent_mt_max"
)
required_columns <- c("Directory", "Name", qc_columns)
if (!all(required_columns %in% colnames(sample_metadata))) {
  stop(
    "Sample metadata is missing one or more required sample or QC columns.",
    call. = FALSE
  )
}
if (any(!vapply(sample_metadata[qc_columns], is.numeric, logical(1)))) {
  stop("All QC threshold columns must be numeric.", call. = FALSE)
}

sample_names <- sample_metadata$Name
count_matrices <- lapply(seq_len(nrow(sample_metadata)), function(index) {
  matrix_directory <- file.path(
    raw_dir,
    paste0(sample_metadata$Directory[index], "_", sample_metadata$Name[index])
  )
  BPCells::open_matrix_dir(
    dir = require_input(matrix_directory, "BPCells count matrix")
  )
})
names(count_matrices) <- sample_names

mMo <- Seurat::CreateSeuratObject(
  counts = count_matrices,
  min.cells = 3,
  min.features = 200
)
mMo[["percent.mt"]] <- Seurat::PercentageFeatureSet(mMo, pattern = "^mt-")
for (column in setdiff(
  colnames(sample_metadata),
  c("Directory", "orig.ident", qc_columns)
)) {
  mMo[[column]] <- sample_metadata[[column]][
    match(mMo$orig.ident, sample_metadata$Name)
  ]
}

# Apply the prespecified sample-specific thresholds recorded in the metadata.
mMo$QC <- "Remove"
for (index in seq_along(sample_names)) {
  keep <- mMo$orig.ident == sample_names[index] &
    mMo$nCount_RNA < sample_metadata$nCount_RNA_max[index] &
    mMo$nFeature_RNA > sample_metadata$nFeature_RNA_min[index] &
    mMo$nFeature_RNA < sample_metadata$nFeature_RNA_max[index] &
    mMo$percent.mt < sample_metadata$percent_mt_max[index]
  mMo$QC[keep] <- "Keep"
}
mMo <- mMo[, mMo$QC == "Keep"]

# Normalize the full object and construct a leverage-score sketch for integration.
options(future.globals.maxSize = 200 * 1024^3)
mMo <- Seurat::NormalizeData(mMo)
mMo <- Seurat::FindVariableFeatures(mMo, verbose = FALSE)
mMo <- Seurat::SketchData(
  object = mMo,
  ncells = 5000,
  method = "LeverageScore",
  sketched.assay = "sketch"
)
Seurat::DefaultAssay(mMo) <- "sketch"
mMo <- Seurat::FindVariableFeatures(mMo, verbose = FALSE)
mMo <- Seurat::ScaleData(mMo, verbose = FALSE)
mMo <- Seurat::RunPCA(mMo, verbose = FALSE)
mMo <- Seurat::IntegrateLayers(
  object = mMo,
  method = Seurat::RPCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.rpca",
  verbose = FALSE
)
mMo <- Seurat::FindNeighbors(
  mMo,
  reduction = "integrated.rpca",
  dims = 1:30
)
mMo <- Seurat::RunUMAP(
  mMo,
  reduction = "integrated.rpca",
  dims = 1:30,
  umap.method = "umap-learn",
  metric = "correlation",
  return.model = TRUE,
  verbose = FALSE
)
mMo[["sketch"]] <- SeuratObject::JoinLayers(mMo[["sketch"]])
mMo$sketch.cells <- colnames(mMo) %in% colnames(mMo[["sketch"]]$data)

saveRDS(mMo, file.path(processing_dir, "mmo_integrated.rds"))

mMo_sketch <- subset(mMo, subset = sketch.cells)
mMo_sketch[["RNA"]] <- NULL
saveRDS(mMo_sketch, file.path(processing_dir, "mmo_sketch_cells.rds"))
