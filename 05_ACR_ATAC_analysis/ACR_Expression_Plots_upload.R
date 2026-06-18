library(rtracklayer)
library(GenomicFeatures)
library(ChIPseeker)
library(ggplot2)
library(data.table)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggpubr)
library(broom)
library(cowplot)

if (requireNamespace("txdbmaker", quietly = TRUE)) {
  library(txdbmaker)
}

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 7) {
  stop(
    "Usage:\n",
    "Rscript 12de_ACR_Expression_Plots_upload.R ",
    "sp1.gff3 sp2.gff3 sp1.tpm sp2.tpm sp1_acr.bed sp2_acr.bed out_dir ",
    "[sp1_name] [sp2_name]\n"
  )
}

sp1_gff_file <- args[1]
sp2_gff_file <- args[2]
sp1_tpm_file <- args[3]
sp2_tpm_file <- args[4]
sp1_peak_file <- args[5]
sp2_peak_file <- args[6]
out_dir <- args[7]
sp1_name <- ifelse(length(args) >= 8, args[8], "H. strobilaceum")
sp2_name <- ifelse(length(args) >= 9, args[9], "K. cuspidatum")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

make_txdb <- function(gff_file) {
  suppressWarnings({
    if (requireNamespace("txdbmaker", quietly = TRUE)) {
      txdbmaker::makeTxDbFromGFF(gff_file)
    } else {
      GenomicFeatures::makeTxDbFromGFF(gff_file)
    }
  })
}

process_species_data <- function(species_name, gff_file, tpm_file, peak_file) {
  message("Processing ", species_name, " ...")

  txdb <- make_txdb(gff_file)
  peaks <- rtracklayer::import(peak_file, format = "bed")

  peak_anno <- ChIPseeker::annotatePeak(
    peaks,
    TxDb = txdb,
    tssRegion = c(-3000, 3000),
    verbose = FALSE
  )

  anno_df <- as.data.frame(peak_anno@anno)

  if (!all(c("distanceToTSS", "geneId") %in% colnames(anno_df))) {
    stop("ChIPseeker annotation lacks distanceToTSS or geneId columns for ", species_name)
  }

  peak_distance_data <- data.frame(
    distance = abs(as.numeric(anno_df$distanceToTSS)),
    geneId = as.character(anno_df$geneId),
    species = species_name,
    stringsAsFactors = FALSE
  )

  if (!file.exists(tpm_file)) {
    stop("TPM file not found: ", tpm_file)
  }

  tpm_data <- fread(tpm_file)

  if (ncol(tpm_data) < 2) {
    stop("TPM file should contain at least two columns: ", tpm_file)
  }

  first_col_name <- names(tpm_data)[1]
  setnames(tpm_data, first_col_name, "geneId")

  tpm_cols <- setdiff(names(tpm_data), "geneId")
  tpm_data[, mean_tpm := rowMeans(.SD, na.rm = TRUE), .SDcols = tpm_cols]
  tpm_data <- tpm_data[, .(geneId, mean_tpm)]
  tpm_data$geneId <- as.character(tpm_data$geneId)
  tpm_data$log2_tpm <- log2(tpm_data$mean_tpm + 0.01)

  expressed_genes <- tpm_data[mean_tpm > 0]
  bin_labels <- c("Low", "Medium", "High")

  if (nrow(expressed_genes) >= 3) {
    breaks <- quantile(
      expressed_genes$log2_tpm[is.finite(expressed_genes$log2_tpm)],
      probs = c(0, 0.33, 0.67, 1),
      na.rm = TRUE
    )
    breaks <- unique(breaks)

    if (length(breaks) == 4) {
      expressed_genes$bin <- cut(
        expressed_genes$log2_tpm,
        breaks = breaks,
        labels = bin_labels,
        include.lowest = TRUE,
        right = TRUE
      )
    } else {
      stop("Not enough unique quantile breaks to create three expression bins for ", species_name)
    }
  } else {
    stop("Too few expressed genes to create three expression bins for ", species_name)
  }

  plot_d_data <- merge(peak_distance_data, expressed_genes, by = "geneId", all.x = TRUE) %>%
    filter(!is.na(bin))

  plot_d_data$bin <- factor(plot_d_data$bin, levels = bin_labels)

  all_genes <- tpm_data[, .(geneId)]
  all_genes <- merge(all_genes, expressed_genes[, .(geneId, bin)], by = "geneId", all.x = TRUE)
  all_genes[is.na(bin), bin := "Non-Expressed"]

  peaks_per_gene <- anno_df %>%
    mutate(geneId = as.character(geneId)) %>%
    group_by(geneId) %>%
    summarise(acr_count = n(), .groups = "drop")

  gene_summary <- merge(all_genes, peaks_per_gene, by = "geneId", all.x = TRUE)
  gene_summary[is.na(acr_count), acr_count := 0]
  gene_summary$has_peak <- ifelse(gene_summary$acr_count > 0, 1, 0)

  plot_b_data <- gene_summary %>%
    filter(bin != "Non-Expressed") %>%
    group_by(bin) %>%
    summarise(
      pct_genes_with_peak = mean(has_peak) * 100,
      avg_acrs_per_gene = mean(acr_count),
      .groups = "drop"
    ) %>%
    mutate(species = species_name)

  plot_b_data$bin <- factor(plot_b_data$bin, levels = bin_labels)

  list(
    plot_d_data = plot_d_data,
    plot_b_data = plot_b_data
  )
}

sp1_results <- process_species_data(sp1_name, sp1_gff_file, sp1_tpm_file, sp1_peak_file)
sp2_results <- process_species_data(sp2_name, sp2_gff_file, sp2_tpm_file, sp2_peak_file)

combined_plot_d <- rbind(sp1_results$plot_d_data, sp2_results$plot_d_data)
combined_plot_b <- rbind(sp1_results$plot_b_data, sp2_results$plot_b_data)

combined_plot_d$species <- factor(combined_plot_d$species, levels = c(sp1_name, sp2_name))
combined_plot_b$species <- factor(combined_plot_b$species, levels = c(sp1_name, sp2_name))
combined_plot_d$bin <- factor(combined_plot_d$bin, levels = c("Low", "Medium", "High"))
combined_plot_b$bin <- factor(combined_plot_b$bin, levels = c("Low", "Medium", "High"))

write.table(
  combined_plot_d,
  file = file.path(out_dir, "ACR_distance_expression_bin_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  combined_plot_b,
  file = file.path(out_dir, "ACR_expression_bin_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

species_colors <- c("#229AB3", "#EBAC24")
names(species_colors) <- c(sp1_name, sp2_name)

bin_levels <- c("Low", "Medium", "High")

plot_d <- ggplot(combined_plot_d, aes(x = bin, y = distance + 1, fill = species)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = species_colors, name = "Species") +
  scale_y_log10(
    breaks = c(10, 100, 1000, 10000, 100000),
    labels = c("10", "100", "1k", "10k", "100k")
  ) +
  coord_cartesian(ylim = c(10, 100000), clip = "off") +
  ggpubr::stat_compare_means(
    aes(group = species),
    method = "wilcox.test",
    label = "p.format",
    label.y.npc = "top",
    vjust = -0.5,
    size = 4
  ) +
  labs(
    title = "d. Gene Expression vs ACR Distance",
    x = "Gene Expression Bin",
    y = "Median Distance to TSS (bp, log scale)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 14),
    legend.position = "top",
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 10),
    axis.title = element_text(size = 12, face = "bold")
  )

plot_b_melted <- pivot_longer(
  combined_plot_b,
  cols = c("pct_genes_with_peak", "avg_acrs_per_gene"),
  names_to = "Metric",
  values_to = "Value"
)

correlation_stats <- plot_b_melted %>%
  mutate(bin_numeric = as.numeric(bin)) %>%
  group_by(species, Metric) %>%
  summarise(
    test_result = list(broom::tidy(cor.test(bin_numeric, Value, method = "spearman", exact = FALSE))),
    .groups = "drop"
  ) %>%
  tidyr::unnest(test_result) %>%
  mutate(
    p_label = if_else(p.value < 0.001, "p < 0.001", sprintf("p = %.3f", p.value)),
    r_label = sprintf("R = %.2f", estimate),
    full_label = paste(r_label, p_label, sep = "\n")
  )

write.table(
  correlation_stats,
  file = file.path(out_dir, "ACR_expression_bin_correlation.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

plot_b_data_solid <- plot_b_melted %>% filter(Metric == "pct_genes_with_peak")
plot_b_data_dashed <- plot_b_melted %>% filter(Metric == "avg_acrs_per_gene")

corr_stats_solid <- correlation_stats %>%
  filter(Metric == "pct_genes_with_peak") %>%
  mutate(y_pos = Inf, x_pos = 2, vjust_pos = ifelse(species == sp1_name, 1.5, 3.0))

corr_stats_dashed <- correlation_stats %>%
  filter(Metric == "avg_acrs_per_gene") %>%
  mutate(y_pos = Inf, x_pos = 2, vjust_pos = ifelse(species == sp1_name, 1.5, 3.0))

plot_b1 <- ggplot(
  plot_b_data_solid,
  aes(x = bin, y = Value, group = species, color = species)
) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  geom_text(
    data = corr_stats_solid,
    aes(label = full_label, x = x_pos, y = y_pos, vjust = vjust_pos),
    hjust = 0.5,
    size = 3.5,
    fontface = "italic",
    color = "black",
    inherit.aes = FALSE
  ) +
  labs(title = "B1. % Genes with ACR", x = NULL, y = "% Genes with ACR") +
  scale_color_manual(values = species_colors) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 14),
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title = element_text(size = 12, face = "bold")
  )

plot_b2 <- ggplot(
  plot_b_data_dashed,
  aes(x = bin, y = Value, group = species, color = species)
) +
  geom_line(linewidth = 1.2, linetype = "dashed") +
  geom_point(size = 3, shape = 17) +
  geom_text(
    data = corr_stats_dashed,
    aes(label = full_label, x = x_pos, y = y_pos, vjust = vjust_pos),
    hjust = 0.5,
    size = 3.5,
    fontface = "italic",
    color = "black",
    inherit.aes = FALSE
  ) +
  labs(title = "B2. Avg ACRs per Gene", x = "Gene Expression Bin", y = "Avg ACRs per Gene") +
  scale_color_manual(values = species_colors) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 14),
    legend.position = "none",
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 10),
    axis.title = element_text(size = 12, face = "bold")
  )

shared_legend <- cowplot::get_legend(plot_d)
plot_d_no_legend <- plot_d + theme(legend.position = "none")
plot_b_stacked <- plot_b1 + plot_b2 + plot_layout(ncol = 1)
combined_plot_db <- plot_d_no_legend + plot_b_stacked + plot_layout(widths = c(1, 1))
final_plot_with_legend <- cowplot::plot_grid(
  shared_legend,
  combined_plot_db,
  ncol = 1,
  rel_heights = c(0.1, 1)
)

print(final_plot_with_legend)

ggsave(file.path(out_dir, "ACR_Expression_Plots_DB_3bins.pdf"), final_plot_with_legend, width = 14, height = 8)
ggsave(file.path(out_dir, "ACR_Expression_Plots_DB_3bins.png"), final_plot_with_legend, width = 14, height = 8, dpi = 300, bg = "white")

ggsave(file.path(out_dir, "ACR_distance_by_expression_bin.pdf"), plot_d, width = 7, height = 5)
ggsave(file.path(out_dir, "ACR_percent_genes_with_ACR.pdf"), plot_b1, width = 6, height = 4)
ggsave(file.path(out_dir, "ACR_average_ACRs_per_gene.pdf"), plot_b2, width = 6, height = 4)
