# Portable paths and shared analytical helper functions.

mmo_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit)) normalizePath(sub("^--file=", "", hit[[1]]), mustWork = FALSE) else ""
}

mmo_repo_root <- Sys.getenv("MMO_REPO_ROOT", unset = "")
if (!nzchar(mmo_repo_root)) {
  script_path <- mmo_script_path()
  mmo_repo_root <- if (nzchar(script_path)) dirname(script_path) else getwd()
  if (basename(mmo_repo_root) %in% c("R", "python")) {
    mmo_repo_root <- dirname(mmo_repo_root)
  }
}
mmo_repo_root <- normalizePath(mmo_repo_root, mustWork = FALSE)

mmo_data_dir <- Sys.getenv("MMO_DATA_DIR", unset = file.path(mmo_repo_root, "data"))
mmo_results_dir <- Sys.getenv("MMO_RESULTS_DIR", unset = file.path(mmo_repo_root, "results"))

data_path <- function(...) file.path(mmo_data_dir, ...)
result_path <- function(...) file.path(mmo_results_dir, ...)

require_input <- function(path, description = "input") {
  if (!file.exists(path)) {
    stop(
      description, " was not found: ", path,
      "\nSee data/README.md for input sources and the expected directory layout.",
      call. = FALSE
    )
  }
  path
}

make_output_dir <- function(...) {
  path <- result_path(...)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

load_mmo_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Missing R packages: ", paste(missing, collapse = ", "),
      ". Install them before running the analysis.",
      call. = FALSE
    )
  }
  invisible(lapply(packages, function(package) {
    suppressPackageStartupMessages(library(package, character.only = TRUE))
  }))
}

# Analytical helper functions used throughout the scRNA-seq analysis.

CombineDEG <- function(
    df1,
    df2,
    gene_col = "gene",
    p_col = "p_val_adj",
    fc_col = "avg_log2FC",
    method_p = c("stouffer", "minp", "fisher"),
    eps = 1e-300,
    require_both = TRUE,
    require_same_direction = TRUE,
    weight_by = c("p", "none"),
    keep_p_comb = FALSE
) {
  method_p <- match.arg(method_p)
  weight_by <- match.arg(weight_by)
  to_minimum_table <- function(df) {
    df <- as.data.frame(df)
    gene <- if (gene_col %in% colnames(df)) as.character(df[[gene_col]]) else rownames(df)
    if (is.null(gene) || all(gene == "")) stop("No gene identifiers were found.", call. = FALSE)
    if (!all(c(p_col, fc_col) %in% colnames(df))) {
      stop("The DEG table is missing adjusted p-values or fold changes.", call. = FALSE)
    }
    output <- data.frame(
      gene = gene,
      p = as.numeric(df[[p_col]]),
      fc = as.numeric(df[[fc_col]]),
      stringsAsFactors = FALSE
    )
    output$p[output$p <= 0] <- eps
    output |>
      dplyr::group_by(gene) |>
      dplyr::arrange(p, dplyr::desc(abs(fc))) |>
      dplyr::slice(1) |>
      dplyr::ungroup()
  }
  first <- to_minimum_table(df1) |> dplyr::rename(p.1 = p, fc.1 = fc)
  second <- to_minimum_table(df2) |> dplyr::rename(p.2 = p, fc.2 = fc)
  combined <- dplyr::full_join(first, second, by = "gene")
  if (require_both) {
    combined <- combined |>
      dplyr::filter(!is.na(p.1), !is.na(p.2), !is.na(fc.1), !is.na(fc.2))
  }
  combined <- combined |>
    dplyr::mutate(direction_consistent = sign(fc.1) == sign(fc.2))
  if (require_same_direction) {
    combined <- dplyr::filter(combined, direction_consistent)
  }
  if (method_p == "minp") {
    minimum_p <- pmin(combined$p.1, combined$p.2, na.rm = TRUE)
    minimum_p[minimum_p <= 0 | is.na(minimum_p)] <- eps
    combined$log10p_comb <- log10(minimum_p)
  } else if (method_p == "fisher") {
    statistic <- -2 * (log(pmax(combined$p.1, eps)) + log(pmax(combined$p.2, eps)))
    combined$log10p_comb <- stats::pchisq(
      statistic,
      df = 4,
      lower.tail = FALSE,
      log.p = TRUE
    ) / log(10)
  } else {
    z1 <- stats::qnorm(pmax(combined$p.1, eps) / 2, lower.tail = FALSE) * sign(combined$fc.1)
    z2 <- stats::qnorm(pmax(combined$p.2, eps) / 2, lower.tail = FALSE) * sign(combined$fc.2)
    combined$z_comb <- (z1 + z2) / sqrt(2)
    combined$log10p_comb <- (
      log(2) + stats::pnorm(abs(combined$z_comb), lower.tail = FALSE, log.p = TRUE)
    ) / log(10)
  }
  if (weight_by == "none") {
    combined$fc_comb <- rowMeans(cbind(combined$fc.1, combined$fc.2), na.rm = TRUE)
  } else {
    first_weight <- -log10(pmax(combined$p.1, eps))
    second_weight <- -log10(pmax(combined$p.2, eps))
    combined$fc_comb <- (
      combined$fc.1 * first_weight + combined$fc.2 * second_weight
    ) / (first_weight + second_weight)
  }
  combined <- combined |>
    dplyr::mutate(score = (-log10p_comb) * abs(fc_comb)) |>
    dplyr::arrange(dplyr::desc(score), log10p_comb, dplyr::desc(abs(fc_comb)))
  if (keep_p_comb) combined$p_comb <- pmax(10^combined$log10p_comb, eps)
  columns <- c(
    "gene", "p.1", "fc.1", "p.2", "fc.2",
    if (keep_p_comb) "p_comb" else NULL,
    "log10p_comb", "fc_comb", "direction_consistent", "score"
  )
  dplyr::select(combined, dplyr::all_of(columns))
}

get_deg_genes <- function(
    obj,
    group,
    celltype = "recMacs",
    padj_cutoff = 0.05,
    log2fc_cutoff = NULL,
    direction = c("up", "down", "all")
) {
  direction <- match.arg(direction)
  table_data <- obj[[group]][[celltype]] |>
    as.data.frame() |>
    dplyr::filter(!is.na(gene), p_val_adj < padj_cutoff)
  if (!is.null(log2fc_cutoff)) {
    table_data <- switch(
      direction,
      up = dplyr::filter(table_data, avg_log2FC > log2fc_cutoff),
      down = dplyr::filter(table_data, avg_log2FC < -log2fc_cutoff),
      all = dplyr::filter(table_data, abs(avg_log2FC) > log2fc_cutoff)
    )
  } else if (direction == "up") {
    table_data <- dplyr::filter(table_data, avg_log2FC > 0)
  } else if (direction == "down") {
    table_data <- dplyr::filter(table_data, avg_log2FC < 0)
  }
  unique(table_data$gene)
}

# Wrappers around Seurat marker-finding functions: a failed comparison
# is recorded as an empty data frame so the remaining nested analyses continue.
FindMarkers.tryCatch <- function(
    object,
    ident.1 = NULL,
    ident.2 = NULL,
    latent.vars = NULL,
    group.by = NULL,
    subset.ident = NULL,
    assay = NULL,
    reduction = NULL,
    ...
) {
  tryCatch({
    Seurat::FindMarkers(
      object,
      ident.1 = ident.1,
      ident.2 = ident.2,
      latent.vars = latent.vars,
      group.by = group.by,
      subset.ident = subset.ident,
      assay = assay,
      reduction = reduction,
      ...
    )
  }, error = function(e) {
    message("Error in FindMarkers: ", conditionMessage(e))
    return(data.frame())
  })
}

FindAllMarkers.tryCatch <- function(
    object,
    assay = NULL,
    features = NULL,
    logfc.threshold = 0.1,
    test.use = "wilcox",
    slot = "data",
    min.pct = 0.01,
    min.diff.pct = -Inf,
    node = NULL,
    verbose = TRUE,
    only.pos = FALSE,
    max.cells.per.ident = Inf,
    random.seed = 1,
    latent.vars = NULL,
    min.cells.feature = 3,
    min.cells.group = 3,
    mean.fxn = NULL,
    fc.name = NULL,
    base = 2,
    return.thresh = 0.01,
    densify = FALSE,
    ...
) {
  tryCatch({
    Seurat::FindAllMarkers(
      object = object,
      assay = assay,
      features = features,
      logfc.threshold = logfc.threshold,
      test.use = test.use,
      slot = slot,
      min.pct = min.pct,
      min.diff.pct = min.diff.pct,
      node = node,
      verbose = verbose,
      only.pos = only.pos,
      max.cells.per.ident = max.cells.per.ident,
      random.seed = random.seed,
      latent.vars = latent.vars,
      min.cells.feature = min.cells.feature,
      min.cells.group = min.cells.group,
      mean.fxn = mean.fxn,
      fc.name = fc.name,
      base = base,
      return.thresh = return.thresh,
      densify = densify,
      ...
    )
  }, error = function(e) {
    message("Error in FindAllMarkers: ", conditionMessage(e))
    return(data.frame())
  })
}
