#!/usr/bin/env Rscript

# Generate the summary figures represented by the deposited result tables.

source(file.path("R", "00_helpers.R"))
load_mmo_packages(c("ggplot2", "dplyr"))
figure_dir <- make_output_dir("figures")

save_plot <- function(plot, filename, width, height) {
  ggplot2::ggsave(
    file.path(figure_dir, filename), plot,
    width = width, height = height, units = "in", device = cairo_pdf
  )
}

cn_file <- result_path(
  "xenium", "spatial_statistics", "cellular_neighborhoods",
  "cell_type_enrichment_by_condition.csv"
)
if (file.exists(cn_file)) {
  cn <- read.csv(cn_file, check.names = FALSE)
  p <- ggplot(cn, aes(cellular_neighborhood, Clean.Cell.Types,
                      fill = mean_log2_enrichment)) +
    geom_tile() +
    facet_wrap(~condition) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B") +
    labs(x = NULL, y = NULL, fill = "Mean log2\nenrichment") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(p, "cellular_neighborhood_enrichment.pdf", 10, 6)
}

for (branch in c("CD206hi", "CD206lo")) {
  scenic_file <- result_path(
    "scenic", "summary", paste0("regulon_consensus_", branch, ".csv")
  )
  if (file.exists(scenic_file)) {
    scenic <- read.csv(scenic_file, check.names = FALSE) %>%
      arrange(consensus_rank) %>% head(10) %>%
      mutate(tf = factor(tf, levels = rev(tf)))
    p <- ggplot(scenic, aes(consensus_rank, tf)) +
      geom_point(size = 2) +
      scale_x_reverse() +
      labs(x = "Consensus rank", y = NULL) + theme_classic()
    save_plot(p, paste0("scenic_regulons_", branch, ".pdf"), 4.5, 3.5)
  }
}

expression_file <- result_path(
  "xenium", "expression", "recMacs_condition_specific",
  "condition_specific_top_five_genes.csv"
)
if (file.exists(expression_file)) {
  x <- read.csv(expression_file, check.names = FALSE)
  p <- ggplot(x, aes(target_condition, gene)) +
    geom_point(aes(size = target_percent_expressing,
                   color = target_expression)) +
    scale_color_viridis_c() +
    labs(x = NULL, y = NULL, size = "% expressing", color = "Mean expression") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(p, "xenium_condition_specific_genes.pdf", 6, 5)
}
