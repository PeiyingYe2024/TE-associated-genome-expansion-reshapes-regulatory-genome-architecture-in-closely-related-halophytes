library(ggplot2)
library(dplyr)
library(data.table)
library(scales)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop(
    "Usage:\n",
    "Rscript 12b_ACR_to_TSS_distance_plot_upload.R ",
    "sp1_ACR_to_TSS_distances.txt sp2_ACR_to_TSS_distances.txt out_dir ",
    "[sp1_name] [sp2_name]\n"
  )
}

sp1_dist_file <- args[1]
sp2_dist_file <- args[2]
out_dir <- args[3]
sp1_name <- ifelse(length(args) >= 4, args[4], "H. strobilaceum")
sp2_name <- ifelse(length(args) >= 5, args[5], "K. cuspidatum")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_distance <- function(file, species_name) {
  if (!file.exists(file)) {
    stop("File not found: ", file)
  }
  df <- fread(file, header = FALSE, col.names = "distance", data.table = FALSE)
  df$species <- species_name
  df
}

sp1_distances <- read_distance(sp1_dist_file, sp1_name)
sp2_distances <- read_distance(sp2_dist_file, sp2_name)

combined_distances <- bind_rows(sp1_distances, sp2_distances) %>%
  mutate(
    distance = abs(as.numeric(distance)),
    distance = ifelse(distance == 0, 1, distance),
    species = factor(species, levels = c(sp1_name, sp2_name))
  ) %>%
  filter(!is.na(distance), is.finite(distance), distance > 0)

write.table(
  combined_distances,
  file = file.path(out_dir, "ACR_to_TSS_distance.plot_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

ks_result <- ks.test(
  combined_distances$distance[combined_distances$species == sp1_name],
  combined_distances$distance[combined_distances$species == sp2_name]
)

p_value <- ks_result$p.value
p_label <- ifelse(
  p_value < 2.2e-16,
  "K-S test: p < 2.2e-16",
  sprintf("K-S test: p = %.3e", p_value)
)

write.table(
  data.frame(test = "ks.test", p_value = p_value, label = p_label),
  file = file.path(out_dir, "ACR_to_TSS_distance.KS_test.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

species_colors <- c("#229AB3", "#EBAC24")
names(species_colors) <- c(sp1_name, sp2_name)

density_sp1 <- density(combined_distances$distance[combined_distances$species == sp1_name & combined_distances$distance < 1000000])
density_sp2 <- density(combined_distances$distance[combined_distances$species == sp2_name & combined_distances$distance < 1000000])
plot_y_top <- max(density_sp1$y, density_sp2$y, na.rm = TRUE)

two_kb_threshold <- 2000

plot_f <- ggplot(combined_distances, aes(x = distance, color = species)) +
  geom_density(linewidth = 0.8) +
  scale_color_manual(values = species_colors, name = "Species") +
  scale_x_log10(
    breaks = c(1, 10, 100, 1000, 10000, 100000, 1000000),
    labels = c("0", "10", "100", "1k", "10k", "100k", "1M"),
    limits = c(1, 1000000)
  ) +
  geom_vline(xintercept = two_kb_threshold, linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate(
    "text",
    x = two_kb_threshold,
    y = plot_y_top * 0.8,
    label = "2 kb",
    vjust = -0.5,
    hjust = -0.1,
    color = "red",
    size = 3.5
  ) +
  annotate(
    "text",
    x = 1000000,
    y = plot_y_top,
    label = p_label,
    vjust = 1,
    hjust = 1,
    color = "black",
    size = 4,
    fontface = "italic"
  ) +
  labs(
    title = "Distance from ACR to nearest gene (TSS)",
    x = "Distance to TSS (bp, log scale)",
    y = "Relative density"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold"),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    axis.title.x = element_text(vjust = -0.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    axis.text.y = element_text(color = "black")
  )

print(plot_f)

ggsave(file.path(out_dir, "ACR_to_TSS_distance_plot_with_stats.pdf"), plot_f, width = 7, height = 5)
ggsave(file.path(out_dir, "ACR_to_TSS_distance_plot_with_stats.png"), plot_f, width = 7, height = 5, dpi = 300, bg = "white")
