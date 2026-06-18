library(ggplot2)
library(dplyr)
library(patchwork)
library(data.table)
library(scales)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 5) {
  stop(
    "Usage:\n",
    "Rscript 12a_ACR_number_length_percentage_upload.R ",
    "sp1_acr.bed sp2_acr.bed sp1_genome_size sp2_genome_size out_dir ",
    "[sp1_name] [sp2_name]\n"
  )
}

sp1_peak_file <- args[1]
sp2_peak_file <- args[2]
sp1_genome_size <- as.numeric(args[3])
sp2_genome_size <- as.numeric(args[4])
out_dir <- args[5]
sp1_name <- ifelse(length(args) >= 6, args[6], "H. strobilaceum")
sp2_name <- ifelse(length(args) >= 7, args[7], "K. cuspidatum")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

calculate_total_length <- function(bed_file_path) {
  if (!file.exists(bed_file_path)) {
    stop("File not found: ", bed_file_path)
  }
  bed_data <- fread(
    bed_file_path,
    select = c(1, 2, 3),
    col.names = c("chr", "start", "end"),
    data.table = TRUE
  )
  bed_data[, length := end - start]
  list(
    count = nrow(bed_data),
    length_bp = sum(bed_data$length, na.rm = TRUE)
  )
}

sp1_stats <- calculate_total_length(sp1_peak_file)
sp2_stats <- calculate_total_length(sp2_peak_file)

df_summary <- data.frame(
  species = c(sp1_name, sp2_name),
  acr_number = c(sp1_stats$count, sp2_stats$count),
  total_length_mb = c(sp1_stats$length_bp / 1e6, sp2_stats$length_bp / 1e6),
  percentage_genome = c(
    sp1_stats$length_bp / sp1_genome_size * 100,
    sp2_stats$length_bp / sp2_genome_size * 100
  ),
  stringsAsFactors = FALSE
)

df_summary$species <- factor(df_summary$species, levels = c(sp1_name, sp2_name))

write.table(
  df_summary,
  file = file.path(out_dir, "ACR_number_length_percentage.summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

prop_test_result <- prop.test(
  x = c(sp1_stats$length_bp, sp2_stats$length_bp),
  n = c(sp1_genome_size, sp2_genome_size)
)

p_value <- prop_test_result$p.value
p_value_formatted <- ifelse(
  p_value < 2.2e-16,
  "p < 2.2e-16",
  sprintf("p = %.3e", p_value)
)

write.table(
  data.frame(test = "prop.test", p_value = p_value, label = p_value_formatted),
  file = file.path(out_dir, "ACR_length_genome_percentage.prop_test.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

species_colors <- c("#229AB3", "#EBAC24")
names(species_colors) <- c(sp1_name, sp2_name)

base_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold"),
    axis.text.x = element_text(face = "italic", color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "none"
  )

plot_a <- ggplot(df_summary, aes(x = species, y = acr_number, fill = species)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = scales::comma(acr_number)), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = species_colors) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  labs(title = "a. ACR number", x = NULL, y = "ACR number") +
  base_theme

plot_b <- ggplot(df_summary, aes(x = species, y = total_length_mb, fill = species)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = sprintf("%.2f", total_length_mb)), vjust = -0.5, size = 3.5) +
  annotate(
    "text",
    x = 2,
    y = max(df_summary$total_length_mb) * 0.9,
    label = p_value_formatted,
    hjust = 1,
    vjust = 1,
    size = 3.5,
    fontface = "italic"
  ) +
  scale_fill_manual(values = species_colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "b. Total length of ACRs (Mb)", x = NULL, y = "Total length of ACRs (Mb)") +
  base_theme

plot_c <- ggplot(df_summary, aes(x = species, y = percentage_genome, fill = species)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = sprintf("%.2f%%", percentage_genome)), vjust = -0.5, size = 3.5) +
  annotate(
    "text",
    x = 2,
    y = max(df_summary$percentage_genome) * 0.9,
    label = p_value_formatted,
    hjust = 1,
    vjust = 1,
    size = 3.5,
    fontface = "italic"
  ) +
  scale_fill_manual(values = species_colors) +
  scale_y_continuous(labels = scales::percent_format(scale = 1), expand = expansion(mult = c(0, 0.1))) +
  labs(title = "c. Percentage of total genome", x = NULL, y = "Percentage of total genome (%)") +
  base_theme

combined_plot <- plot_a / plot_b / plot_c

print(combined_plot)

ggsave(file.path(out_dir, "ACR_summary_plots.pdf"), combined_plot, width = 6, height = 9)
ggsave(file.path(out_dir, "ACR_summary_plots.png"), combined_plot, width = 6, height = 9, dpi = 300, bg = "white")
