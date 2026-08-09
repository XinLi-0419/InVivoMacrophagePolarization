#!/usr/bin/env Rscript

# Test gene associations with branch pseudotime and enrich positive genes for
# biological-process GO terms.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c(
  "Seurat", "dplyr", "Matrix", "org.Mm.eg.db", "topGO", "GO.db"
))

data_dir <- make_output_dir("trajectory", "branch_deg_go")
obj <- readRDS(require_input(
  data_path("processed", "trajectory", "trajectory_object.rds"),
  "annotated trajectory object"
))
DefaultAssay(obj) <- "RNA"
expr_mat <- GetAssayData(obj, assay = "RNA", layer = "data")

make_branch_subset <- function(object, pseudotime_col, endpoint_label) {
  meta <- object@meta.data
  keep <- meta$TrajectoryCellType %in% c("recMacs", endpoint_label) &
    is.finite(meta[[pseudotime_col]])
  out <- data.frame(
    cell = colnames(object)[keep],
    TrajectoryCellType = as.character(meta$TrajectoryCellType[keep]),
    pseudotime = as.numeric(meta[[pseudotime_col]][keep]),
    stringsAsFactors = FALSE
  )
  out <- out[order(out$pseudotime), , drop = FALSE]
  out$TrajectoryCellType <- factor(
    out$TrajectoryCellType,
    levels = c("recMacs", endpoint_label)
  )
  out
}

compute_branch_deg <- function(expr_matrix, branch_df) {
  branch_cells <- branch_df$cell
  x <- branch_df$pseudotime
  x_centered <- x - mean(x)
  x_sd <- stats::sd(x)
  n <- length(x)
  expr_sub <- expr_matrix[, branch_cells, drop = FALSE]
  gene_mean <- Matrix::rowMeans(expr_sub)
  gene_mean_sq <- Matrix::rowMeans(expr_sub^2)
  gene_var <- pmax((gene_mean_sq - gene_mean^2) * n / (n - 1), 0)
  gene_sd <- sqrt(gene_var)
  cov_num <- as.numeric((expr_sub %*% x_centered) / (n - 1))
  cor_val <- cov_num / (gene_sd * x_sd)
  cor_val[!is.finite(cor_val)] <- 0
  cor_val <- pmax(pmin(cor_val, 0.999999), -0.999999)
  t_stat <- cor_val * sqrt((n - 2) / pmax(1 - cor_val^2, 1e-12))
  p_val <- 2 * stats::pt(-abs(t_stat), df = n - 2)
  q_val <- p.adjust(p_val, method = "BH")
  data.frame(
    Gene = rownames(expr_matrix),
    cor = cor_val,
    p_value = p_val,
    q_value = q_val,
    stringsAsFactors = FALSE
  ) %>% arrange(q_value, desc(cor))
}

topGOtable <- function(
    DEgenes,
    BGgenes,
    ontology = "BP",
    annot = annFUN.org,
    mapping = "org.Mm.eg.db",
    geneID = "symbol",
    topTablerows = 500,
    fullNamesInRows = TRUE,
    addGeneToTerms = TRUE,
    writeOutput = FALSE,
    outputFile = "",
    topGO_method2 = "elim",
    do_padj = FALSE) {
  topgo_methods <- c("elim", "weight", "weight01", "lea", "parentchild")
  if (!(topGO_method2 %in% topgo_methods)) {
    stop("Please provide one of the supported topGO methods.")
  }
  DEgenes_input <- factor(as.integer(BGgenes %in% DEgenes))
  names(DEgenes_input) <- BGgenes
  GOdata <- new(
    "topGOdata",
    ontology = ontology,
    allGenes = DEgenes_input,
    nodeSize = 10,
    annot = annot,
    mapping = mapping,
    ID = geneID
  )
  result_method2 <- runTest(GOdata, algorithm = topGO_method2, statistic = "fisher")
  resultClassic <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
  sTab <- GenTable(
    GOdata,
    p.value_method2 = result_method2,
    p.value_classic = resultClassic,
    orderBy = "p.value_method2",
    ranksOf = "p.value_classic",
    topNodes = min(topTablerows, length(score(resultClassic)))
  )
  names(sTab)[which(names(sTab) == "p.value_method2")] <-
    paste0("p.value_", topGO_method2)
  sTab[["p.value_classic"]] <- suppressWarnings(as.numeric(sTab[["p.value_classic"]]))
  method_column <- paste0("p.value_", topGO_method2)
  sTab[[method_column]] <- suppressWarnings(as.numeric(sTab[[method_column]]))
  if (do_padj) {
    sTab[[paste0("padj_BY_", topGO_method2)]] <-
      p.adjust(sTab[[method_column]], method = "BY")
  }
  if (fullNamesInRows) {
    sTab$Term <- sapply(sTab$GO.ID, function(go) Term(GOTERM[[go]]))
  }
  if (addGeneToTerms) {
    SignificantGenes <- sigGenes(GOdata)
    sTab$genes <- sapply(sTab$GO.ID, function(x) {
      genes <- genesInTerm(GOdata, x)
      tmp <- genes[[1]][genes[[1]] %in% SignificantGenes]
      paste(tmp, collapse = ",")
    })
  }
  if (writeOutput) {
    write.table(
      sTab,
      file = outputFile,
      sep = "\t",
      quote = FALSE,
      col.names = TRUE,
      row.names = FALSE
    )
  }
  sTab
}

run_branch_topgo <- function(deg_df, endpoint_label) {
  endpoint_key <- gsub("[^A-Za-z0-9]+", "_", endpoint_label)
  gene_universe <- unique(as.character(deg_df$Gene))
  up_genes <- deg_df %>%
    filter(cor > 0, q_value < 0.05) %>%
    pull(Gene) %>%
    unique()
  if (length(up_genes) < 5) {
    stop(
      "Fewer than five genes meet cor > 0 and q_value < 0.05 for ",
      endpoint_label, "; GO enrichment was not run.", call. = FALSE
    )
  }
  go_df <- topGOtable(
    DEgenes = up_genes,
    BGgenes = gene_universe,
    mapping = "org.Mm.eg.db",
    ontology = "BP",
    topTablerows = 500,
    writeOutput = FALSE,
    topGO_method2 = "elim",
    do_padj = TRUE
  )
  write.csv(
    go_df,
    file.path(data_dir, paste0("topGO_BP_", endpoint_key, ".csv")),
    row.names = FALSE
  )
  go_df
}

run_branch_workflow <- function(endpoint_label, pseudotime_col) {
  endpoint_key <- gsub("[^A-Za-z0-9]+", "_", endpoint_label)
  branch_df <- make_branch_subset(obj, pseudotime_col, endpoint_label)
  write.csv(
    branch_df,
    file.path(data_dir, paste0("BranchCells_", endpoint_key, ".csv")),
    row.names = FALSE
  )
  deg_df <- compute_branch_deg(expr_mat, branch_df)
  write.csv(
    deg_df,
    file.path(data_dir, paste0("DEG_", endpoint_key, ".csv")),
    row.names = FALSE
  )
  go_df <- run_branch_topgo(deg_df, endpoint_label)
  invisible(list(cells = branch_df, DEG = deg_df, topGO = go_df))
}

run_branch_workflow("CD206lo IMs", "pt_to_CD206lo")
run_branch_workflow("CD206hi IMs", "pt_to_CD206hi")
