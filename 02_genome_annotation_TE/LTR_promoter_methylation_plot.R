library(rtracklayer)
library(GenomicRanges)
library(ggplot2)
library(ggpubr)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)

gff_file_sp1 <- args[1]
gff_file_sp2 <- args[2]
bw_file_sp1  <- args[3]
bw_file_sp2  <- args[4]
te_file_sp1  <- args[5]
te_file_sp2  <- args[6]

sp1_name <- args[7]
sp2_name <- args[8]

out_prefix <- ifelse(length(args) >= 9, args[9], "LTR_promoter_methylation")
promoter_upstream <- ifelse(length(args) >= 10, as.numeric(args[10]), 2000)


process_ltr_methylation <- function(gff_path, bw_path, te_path, species_name) {
  
  message("Processing: ", species_name)
  
  gr_gff <- rtracklayer::import(gff_path)
  genes_gr <- gr_gff[gr_gff$type == "gene"]
  
  if (length(genes_gr) == 0) {
    stop("No gene features found in: ", gff_path)
  }
  
  if (!"ID" %in% colnames(mcols(genes_gr))) {
    stop("No ID attribute found in gene features: ", gff_path)
  }
  
  promoters_gr <- GenomicRanges::promoters(
    genes_gr,
    upstream = promoter_upstream,
    downstream = 0
  )
  
  start(promoters_gr) <- pmax(start(promoters_gr), 1)
  
  te_gr <- rtracklayer::import(te_path)
  
  te_type <- as.character(te_gr$type)
  
  if ("Classification" %in% colnames(mcols(te_gr))) {
    te_class <- as.character(mcols(te_gr)$Classification)
  } else {
    te_class <- rep("", length(te_gr))
  }
  
  ltr_gr <- te_gr[
    grepl("LTR", te_type, ignore.case = TRUE) |
      grepl("LTR", te_class, ignore.case = TRUE)
  ]
  
  gene_groups <- rep("w/o LTR", length(genes_gr))
  
  if (length(ltr_gr) > 0) {
    overlaps <- GenomicRanges::findOverlaps(genes_gr, ltr_gr)
    genes_with_ltr_index <- unique(queryHits(overlaps))
    gene_groups[genes_with_ltr_index] <- "w/ LTR"
  }
  
  bw_file <- rtracklayer::BigWigFile(bw_path)
  
  scores_list <- rtracklayer::summary(
    bw_file,
    promoters_gr,
    type = "mean"
  )
  
  mean_meth <- sapply(scores_list, function(x) {
    
    if (length(x) == 0) {
      return(NA_real_)
    }
    
    if (is.data.frame(x) && "score" %in% colnames(x)) {
      return(mean(x$score, na.rm = TRUE))
    }
    
    if ("score" %in% colnames(mcols(x))) {
      return(mean(mcols(x)$score, na.rm = TRUE))
    }
    
    if (is.numeric(x)) {
      return(mean(x, na.rm = TRUE))
    }
    
    return(NA_real_)
  })
  
  df <- data.frame(
    GeneID = as.character(mcols(genes_gr)$ID),
    Methylation = mean_meth,
    Group = gene_groups,
    Species = species_name,
    stringsAsFactors = FALSE
  )
  
  df <- df %>%
    filter(
      !is.na(Methylation),
      is.finite(Methylation)
    )
  
  return(df)
}


data_sp1 <- process_ltr_methylation(
  gff_file_sp1,
  bw_file_sp1,
  te_file_sp1,
  sp1_name
)

data_sp2 <- process_ltr_methylation(
  gff_file_sp2,
  bw_file_sp2,
  te_file_sp2,
  sp2_name
)

plot_data <- rbind(data_sp1, data_sp2)

plot_data$Group <- factor(
  plot_data$Group,
  levels = c("w/o LTR", "w/ LTR")
)

plot_data$Species <- factor(
  plot_data$Species,
  levels = c(sp1_name, sp2_name)
)

plot_data$ColorGroup <- paste(
  plot_data$Species,
  plot_data$Group,
  sep = "_"
)

my_colors <- c(
  "#F5DEB3",
  "#e2a72d",
  "#AFEEEE",
  "#2091a8"
)

names(my_colors) <- c(
  paste(sp1_name, "w/o LTR", sep = "_"),
  paste(sp1_name, "w/ LTR", sep = "_"),
  paste(sp2_name, "w/o LTR", sep = "_"),
  paste(sp2_name, "w/ LTR", sep = "_")
)

write.table(
  plot_data,
  file = paste0(out_prefix, ".promoter_methylation_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p <- ggplot(
  plot_data,
  aes(
    x = Species,
    y = Methylation,
    fill = ColorGroup
  )
) +
  geom_boxplot(
    aes(group = interaction(Species, Group)),
    position = position_dodge(0.8),
    width = 0.6,
    outlier.size = 0.2,
    outlier.alpha = 0.3,
    linewidth = 0.4
  ) +
  scale_fill_manual(
    values = my_colors,
    name = "Group",
    breaks = names(my_colors),
    labels = c(
      paste0(sp1_name, " (w/o LTR)"),
      paste0(sp1_name, " (w/ LTR)"),
      paste0(sp2_name, " (w/o LTR)"),
      paste0(sp2_name, " (w/ LTR)")
    )
  ) +
  ggpubr::stat_compare_means(
    aes(group = Group),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = FALSE,
    label.y.npc = "top",
    symnum.args = list(
      cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
      symbols = c("****", "***", "**", "*", "ns")
    )
  ) +
  labs(
    x = NULL,
    y = "Promoter CG Methylation Level"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "top"
  )

print(p)

ggsave(
  paste0(out_prefix, ".promoter_methylation.pdf"),
  plot = p,
  width = 6,
  height = 6
)