#!/usr/bin/env Rscript

# Rank branch-associated regulons and combine ranks across motif databases.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c("Seurat", "dplyr"))

input_dir <- result_path("scenic", "input")
inference_dir <- result_path("scenic", "inference")
out_dir <- make_output_dir("scenic", "summary")
object <- readRDS(require_input(
  data_path("processed", "trajectory", "trajectory_object.rds"),
  "annotated trajectory object"
))
DefaultAssay(object) <- "RNA"
expression <- GetAssayData(object, assay = "RNA", layer = "data")

metadata <- read.csv(
  require_input(file.path(input_dir, "branch_metadata.csv"), "SCENIC branch metadata"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
rownames(metadata) <- metadata$cell
metadata <- metadata[intersect(colnames(object), rownames(metadata)), , drop = FALSE]

clean_regulon <- function(x) {
  sub("\\s*\\([0-9]+g\\)$", "", sub("\\(\\+\\)$", "", x))
}

read_scenic_set <- function(label) {
  auc <- read.delim(
    require_input(file.path(inference_dir, paste0(label, "_auc.tsv")), "SCENIC AUC table"),
    row.names = 1,
    check.names = FALSE
  )
  colnames(auc) <- make.unique(clean_regulon(colnames(auc)))
  targets <- read.csv(
    require_input(
      file.path(inference_dir, paste0(label, "_regulon_targets.csv")),
      "SCENIC regulon-target table"
    ),
    stringsAsFactors = FALSE
  )
  targets$tf <- clean_regulon(targets$tf)
  targets <- targets %>%
    arrange(tf, target_rank) %>%
    group_by(tf) %>%
    summarise(n_targets = max(n_targets), .groups = "drop")
  cells <- intersect(rownames(auc), rownames(metadata))
  list(
    auc = as.matrix(auc[cells, , drop = FALSE]),
    metadata = metadata[cells, , drop = FALSE],
    targets = targets
  )
}

score_branch <- function(scenic, endpoint, pseudotime_column, database) {
  auc <- scenic$auc
  meta <- scenic$metadata
  other <- setdiff(c("CD206hi IMs", "CD206lo IMs"), endpoint)
  branch_cells <- rownames(meta)[
    meta$TrajectoryCellType %in% c("recMacs", endpoint) &
      is.finite(meta[[pseudotime_column]])
  ]
  endpoint_cells <- rownames(meta)[meta$TrajectoryCellType == endpoint]
  trunk_cells <- rownames(meta)[meta$TrajectoryCellType == "recMacs"]
  other_cells <- rownames(meta)[meta$TrajectoryCellType == other]
  pseudotime <- meta[branch_cells, pseudotime_column]

  correlation <- apply(auc[branch_cells, , drop = FALSE], 2, function(x) {
    suppressWarnings(cor(x, pseudotime, method = "spearman"))
  })
  correlation_p <- apply(auc[branch_cells, , drop = FALSE], 2, function(x) {
    suppressWarnings(cor.test(x, pseudotime, method = "spearman", exact = FALSE)$p.value)
  })
  endpoint_p <- apply(auc, 2, function(x) {
    suppressWarnings(wilcox.test(x[endpoint_cells], x[trunk_cells], exact = FALSE)$p.value)
  })
  target_count <- scenic$targets$n_targets[
    match(colnames(auc), scenic$targets$tf)
  ]
  out <- data.frame(
    database = database,
    branch = endpoint,
    regulon = colnames(auc),
    tf = colnames(auc),
    cor = as.numeric(correlation),
    cor_p = as.numeric(correlation_p),
    endpoint_p = as.numeric(endpoint_p),
    endpoint_vs_trunk = colMeans(auc[endpoint_cells, , drop = FALSE]) -
      colMeans(auc[trunk_cells, , drop = FALSE]),
    endpoint_vs_other = colMeans(auc[endpoint_cells, , drop = FALSE]) -
      colMeans(auc[other_cells, , drop = FALSE]),
    n_targets = target_count,
    stringsAsFactors = FALSE
  )
  out$cor_q <- p.adjust(out$cor_p, method = "BH")
  out$endpoint_q <- p.adjust(out$endpoint_p, method = "BH")
  out$score <- with(
    out,
    pmax(cor, 0) * pmax(endpoint_vs_trunk, 0) *
      (1 + pmax(endpoint_vs_other, 0)) * log1p(pmax(n_targets, 1))
  )
  out %>% arrange(desc(score), desc(cor), endpoint_q)
}

scenic_10k <- read_scenic_set("10k_10k")
scenic_500 <- read_scenic_set("500_100")
rank_hi_10k <- score_branch(scenic_10k, "CD206hi IMs", "pt_to_CD206hi", "10k_10k")
rank_lo_10k <- score_branch(scenic_10k, "CD206lo IMs", "pt_to_CD206lo", "10k_10k")
rank_hi_500 <- score_branch(scenic_500, "CD206hi IMs", "pt_to_CD206hi", "500_100")
rank_lo_500 <- score_branch(scenic_500, "CD206lo IMs", "pt_to_CD206lo", "500_100")

write.csv(rank_hi_10k, file.path(out_dir, "regulon_ranking_10k_CD206hi.csv"), row.names = FALSE)
write.csv(rank_lo_10k, file.path(out_dir, "regulon_ranking_10k_CD206lo.csv"), row.names = FALSE)
write.csv(rank_hi_500, file.path(out_dir, "regulon_ranking_500_CD206hi.csv"), row.names = FALSE)
write.csv(rank_lo_500, file.path(out_dir, "regulon_ranking_500_CD206lo.csv"), row.names = FALSE)

consensus_rank <- function(rank_10k, rank_500) {
  a <- rank_10k %>% mutate(rank_10k = row_number())
  b <- rank_500 %>% mutate(rank_500 = row_number())
  inner_join(a, b, by = c("branch", "tf"), suffix = c("_10k", "_500")) %>%
    mutate(
      consensus_rank = (rank_10k + rank_500) / 2,
      consensus_score = sqrt(pmax(score_10k, 0) * pmax(score_500, 0))
    ) %>%
    arrange(consensus_rank, desc(consensus_score))
}

consensus_hi <- consensus_rank(rank_hi_10k, rank_hi_500)
consensus_lo <- consensus_rank(rank_lo_10k, rank_lo_500)
write.csv(consensus_hi, file.path(out_dir, "regulon_consensus_CD206hi.csv"), row.names = FALSE)
write.csv(consensus_lo, file.path(out_dir, "regulon_consensus_CD206lo.csv"), row.names = FALSE)
