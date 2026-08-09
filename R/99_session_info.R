#!/usr/bin/env Rscript

source(file.path("R", "00_helpers.R"))

active_environment <- Sys.getenv("CONDA_DEFAULT_ENV", unset = "")
if (!identical(active_environment, "mmo-analysis")) {
  stop("Activate the mmo-analysis conda environment before recording versions.",
       call. = FALSE)
}
python <- Sys.which("python")
if (!nzchar(python)) stop("Python executable was not found.", call. = FALSE)
status <- system2(
  python,
  file.path(mmo_repo_root, "python", "99_record_environment.py")
)
if (!identical(status, 0L)) {
  stop("Python environment validation failed.", call. = FALSE)
}

required_r_packages <- c(
  "AnnotationDbi", "BPCells", "data.table", "dplyr", "fgsea", "ggplot2",
  "GO.db", "igraph", "Matrix", "msigdbr", "org.Mm.eg.db", "pcaExplorer",
  "purrr", "RANN", "Seurat", "tibble", "topGO", "UCell"
)
load_mmo_packages(required_r_packages)

package_versions <- data.frame(
  package = required_r_packages,
  version = vapply(required_r_packages, function(x) {
    as.character(utils::packageVersion(x))
  }, character(1)),
  stringsAsFactors = FALSE
)
write.csv(
  package_versions,
  file.path(mmo_repo_root, "R_package_versions.csv"),
  row.names = FALSE
)
capture.output(sessionInfo(), file = file.path(mmo_repo_root, "R_sessionInfo.txt"))
