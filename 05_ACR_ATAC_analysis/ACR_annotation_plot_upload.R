library(rtracklayer)
library(GenomicFeatures)
library(ChIPseeker)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)

if (requireNamespace("txdbmaker", quietly = TRUE)) {
  library(txdbmaker)
}

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 5) {
  stop(
    "Usage:\n",
    "Rscript 12c_ACR_annotation_plot_upload.R ",
    "sp1.gff3 sp2.gff3 sp1_acr.bed sp2_acr.bed out_dir ",
    "[sp1_name] [sp2_name]\n"
  )
}

sp1_gff_file <- args[1]
sp2_gff_file <- args[2]
sp1_peak_file <- args[3]
sp2_peak_file <- args[4]
out_dir <- args[5]
sp1_name <- ifelse(length(args) >= 6, args[6], "H. strobilaceum")
sp2_name <- ifelse(length(args) >= 7, args[7], "K. cuspidatum")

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

process_species_data_for_annotation <- function(species_name, gff_file, peak_file) {
  message("Processing ", species_name, " ...")
  txdb <- make_txdb(gff_file)
  peaks <- rtracklayer::import(peak_file, format = "bed")
  peak_anno <- ChIPseeker::annotatePeak(
    peaks,
    TxDb = txdb,
    tssRegion = c(-3000, 3000),
    verbose = FALSE
  )

  anno_df <- as.data.frame(peak_anno@annoStat)

  plot_h_data <- anno_df %>%
    mutate(
      Feature_Simple = case_when(
        grepl("Promoter", Feature) ~ "Proximal",
        grepl("Exon|Intron|UTR", Feature) ~ "Genic",
        grepl("Intergenic|Downstream", Feature) ~ "Distal",
        TRUE ~ "Other"
      )
    ) %>%
    filter(Feature_Simple != "Other") %>%
    group_by(Feature_Simple) %>%
    summarise(Frequency = sum(Frequency), .groups = "drop") %>%
    mutate(
      Percentage = Frequency / sum(Frequency) * 100,
      species = species_name
    )

  plot_h_data
}

sp1_plot_h_data <- process_species_data_for_annotation(sp1_name, sp1_gff_file, sp1_peak_file)
sp2_plot_h_data <- process_species_data_for_annotation(sp2_name, sp2_gff_file, sp2_peak_file)

combined_plot_h <- rbind(sp1_plot_h_data, sp2_plot_h_data)
combined_plot_h$species <- factor(combined_plot_h$species, levels = c(sp1_name, sp2_name))
combined_plot_h$Feature_Simple <- factor(combined_plot_h$Feature_Simple, levels = c("Proximal", "Genic", "Distal"))

write.table(
  combined_plot_h,
  file = file.path(out_dir, "ACR_annotation_proximal_genic_distal.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

contingency_table <- combined_plot_h %>%
  select(species, Feature_Simple, Frequency) %>%
  pivot_wider(names_from = Feature_Simple, values_from = Frequency, values_fill = 0)

contingency_table_matrix <- contingency_table %>%
  column_to_rownames(var = "species") %>%
  as.matrix()

chi_test_result <- chisq.test(contingency_table_matrix)
p_value_chi <- chi_test_result$p.value
p_value_chi_formatted <- ifelse(
  p_value_chi < 2.2e-16,
  "p < 2.2e-16",
  sprintf("p = %.3e", p_value_chi)
)

write.table(
  data.frame(test = "chisq.test", p_value = p_value_chi, label = p_value_chi_formatted),
  file = file.path(out_dir, "ACR_annotation_chisq_test.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

species_colors <- c("#229AB3", "#EBAC24")
names(species_colors) <- c(sp1_name, sp2_name)

plot_h <- ggplot(combined_plot_h, aes(x = Feature_Simple, y = Percentage, fill = species)) +
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.8),
    width = 0.7,
    color = "grey20",
    linewidth = 0.5
  ) +
  annotate(
    "text",
    x = 3,
    y = max(combined_plot_h$Percentage, na.rm = TRUE) * 1.08,
    label = p_value_chi_formatted,
    hjust = 1,
    size = 4,
    fontface = "italic"
  ) +
  scale_fill_manual(values = species_colors, name = "Species") +
  scale_y_continuous(
    labels = scales::percent_format(scale = 1, accuracy = 1),
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "h. ACR Genome Annotation",
    x = "Genomic Region",
    y = "Percentage of ACRs"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 16),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    axis.text.x = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 13, color = "black")
  )

print(plot_h)

ggsave(file.path(out_dir, "ACR_Annotation_Plot_h_with_pvalue.pdf"), plot_h, width = 7, height = 6)
ggsave(file.path(out_dir, "ACR_Annotation_Plot_h_with_pvalue.png"), plot_h, width = 7, height = 6, dpi = 300, bg = "white")
