library(data.table)
library(dplyr)
library(GenomicRanges)
library(S4Vectors)
library(ggplot2)
library(scales)
library(cowplot)

# =========================
# 参数设置
# =========================

args <- commandArgs(trailingOnly = TRUE)

sp1_pc1_file <- args[1]
sp2_pc1_file <- args[2]

sp1_acr_file <- args[3]
sp2_acr_file <- args[4]

sp1_gene_bed <- args[5]
sp2_gene_bed <- args[6]

sp1_name <- args[7]
sp2_name <- args[8]

out_dir <- args[9]

flip_sp1_pc1 <- ifelse(length(args) >= 10, as.logical(args[10]), FALSE)
flip_sp2_pc1 <- ifelse(length(args) >= 11, as.logical(args[11]), FALSE)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# =========================
# 工具函数
# =========================

read_pc1 <- function(file, species, flip_pc1 = FALSE) {
  
  pc1 <- fread(file, header = FALSE, data.table = FALSE)
  
  if (ncol(pc1) < 4) {
    stop("PC1 bedGraph should contain at least 4 columns: chr start end PC1")
  }
  
  pc1 <- pc1[, 1:4]
  colnames(pc1) <- c("chr", "start", "end", "PC1")
  
  pc1 <- pc1 %>%
    mutate(
      chr = as.character(chr),
      start = as.numeric(start),
      end = as.numeric(end),
      PC1 = as.numeric(PC1)
    )
  
  if (flip_pc1) {
    pc1$PC1 <- -pc1$PC1
  }
  
  pc1 <- pc1 %>%
    mutate(
      Compartment = case_when(
        PC1 > 0 ~ "A compartment",
        PC1 < 0 ~ "B compartment",
        TRUE ~ NA_character_
      ),
      Species = species
    ) %>%
    filter(!is.na(Compartment))
  
  GRanges(
    seqnames = pc1$chr,
    ranges = IRanges(
      start = pc1$start + 1,
      end = pc1$end
    ),
    PC1 = pc1$PC1,
    Compartment = pc1$Compartment,
    Species = pc1$Species
  )
}


read_gene_bed <- function(file) {
  
  gene <- fread(file, header = FALSE, data.table = FALSE)
  
  if (ncol(gene) < 3) {
    stop("Gene BED should contain at least 3 columns: chr start end")
  }
  
  colnames(gene)[1:3] <- c("chr", "start", "end")
  
  if (ncol(gene) >= 4) {
    gene$gene_id <- as.character(gene[[4]])
  } else {
    gene$gene_id <- paste0("gene_", seq_len(nrow(gene)))
  }
  
  gene <- gene %>%
    mutate(
      chr = as.character(chr),
      start = as.numeric(start),
      end = as.numeric(end)
    )
  
  GRanges(
    seqnames = gene$chr,
    ranges = IRanges(
      start = gene$start + 1,
      end = gene$end
    ),
    gene_id = gene$gene_id
  )
}


process_one_species <- function(
    species,
    acr_file,
    pc1_file,
    gene_bed_file,
    flip_pc1 = FALSE
) {
  
  message("Processing ", species, " ...")
  
  acr <- fread(
    acr_file,
    header = FALSE,
    data.table = FALSE
  )
  
  if (ncol(acr) < 3) {
    stop("ACR file must contain at least 3 columns: chr start end")
  }
  
  colnames(acr)[1:3] <- c("chr", "start", "end")
  
  acr <- acr %>%
    mutate(
      chr = as.character(chr),
      start = as.numeric(start),
      end = as.numeric(end),
      ACR_ID = paste0(chr, "_", start, "_", end)
    )
  
  acr_gr <- GRanges(
    seqnames = acr$chr,
    ranges = IRanges(
      start = acr$start + 1,
      end = acr$end
    ),
    ACR_ID = acr$ACR_ID
  )
  
  pc1_gr <- read_pc1(
    pc1_file,
    species = species,
    flip_pc1 = flip_pc1
  )
  
  acr_mid <- resize(
    acr_gr,
    width = 1,
    fix = "center"
  )
  
  ov <- findOverlaps(acr_mid, pc1_gr)
  
  acr_comp <- as.data.frame(ov)
  
  if (nrow(acr_comp) == 0) {
    stop("No overlap between ACR midpoint and PC1 bins for ", species)
  }
  
  colnames(acr_comp)[1:2] <- c("queryHits", "subjectHits")
  
  acr_comp <- acr_comp[order(acr_comp$queryHits, acr_comp$subjectHits), ]
  acr_comp <- acr_comp[!duplicated(acr_comp$queryHits), , drop = FALSE]
  
  acr_df <- data.frame(
    ACR_ID = mcols(acr_gr)$ACR_ID,
    chr = as.character(seqnames(acr_gr)),
    start = start(acr_gr),
    end = end(acr_gr),
    stringsAsFactors = FALSE
  )
  
  acr_df$Compartment <- NA_character_
  acr_df$PC1 <- NA_real_
  
  acr_df$Compartment[acr_comp$queryHits] <-
    mcols(pc1_gr)$Compartment[acr_comp$subjectHits]
  
  acr_df$PC1[acr_comp$queryHits] <-
    mcols(pc1_gr)$PC1[acr_comp$subjectHits]
  
  acr_df <- acr_df %>%
    filter(!is.na(Compartment))
  
  gene_gr <- read_gene_bed(gene_bed_file)
  
  acr_gr2 <- GRanges(
    seqnames = acr_df$chr,
    ranges = IRanges(
      start = acr_df$start,
      end = acr_df$end
    ),
    ACR_ID = acr_df$ACR_ID
  )
  
  nearest <- distanceToNearest(
    acr_gr2,
    gene_gr,
    ignore.strand = TRUE
  )
  
  dist_df <- data.frame(
    queryHits = queryHits(nearest),
    subjectHits = subjectHits(nearest),
    distance_bp = mcols(nearest)$distance
  )
  
  acr_df$distance_bp <- NA_real_
  acr_df$nearest_gene <- NA_character_
  
  acr_df$distance_bp[dist_df$queryHits] <- dist_df$distance_bp
  acr_df$nearest_gene[dist_df$queryHits] <-
    mcols(gene_gr)$gene_id[dist_df$subjectHits]
  
  acr_df <- acr_df %>%
    filter(!is.na(distance_bp)) %>%
    mutate(
      Species = species,
      distance_bp = pmax(distance_bp, 0),
      distance_kb = distance_bp / 1000
    )
  
  acr_df
}


# =========================
# 处理两个物种
# =========================

sp1_df <- process_one_species(
  species = sp1_name,
  acr_file = sp1_acr_file,
  pc1_file = sp1_pc1_file,
  gene_bed_file = sp1_gene_bed,
  flip_pc1 = flip_sp1_pc1
)

sp2_df <- process_one_species(
  species = sp2_name,
  acr_file = sp2_acr_file,
  pc1_file = sp2_pc1_file,
  gene_bed_file = sp2_gene_bed,
  flip_pc1 = flip_sp2_pc1
)

plot_df <- bind_rows(sp1_df, sp2_df)

plot_df$Species <- factor(
  plot_df$Species,
  levels = c(sp1_name, sp2_name)
)

plot_df$Compartment <- factor(
  plot_df$Compartment,
  levels = c("A compartment", "B compartment")
)

write.csv(
  plot_df,
  file.path(out_dir, "ACR_distance_to_nearest_gene_with_AB_compartment.csv"),
  row.names = FALSE
)


# =========================
# 绘图函数
# =========================

plot_distance_density <- function(df, facet_species = TRUE) {
  
  trans_fun <- scales::pseudo_log_trans(
    sigma = 0.001,
    base = 10
  )
  
  breaks_raw <- c(0, 0.001, 0.01, 1, 10, 100, 1000)
  breaks_trans <- trans_fun$transform(breaks_raw)
  
  df2 <- df %>%
    filter(!is.na(distance_kb)) %>%
    mutate(
      distance_kb = pmin(distance_kb, 1000),
      x_plot = trans_fun$transform(distance_kb)
    )
  
  p <- ggplot(
    df2,
    aes(
      x = x_plot,
      color = Compartment
    )
  ) +
    geom_density(
      linewidth = 1.15,
      adjust = 1.2,
      na.rm = TRUE
    ) +
    scale_color_manual(
      values = c(
        "A compartment" = "#0B4F9C",
        "B compartment" = "#9ECBE0"
      )
    ) +
    scale_x_continuous(
      breaks = breaks_trans,
      labels = c("0", "0.001", "0.01", "1", "10", "100", "1,000 (kb)")
    ) +
    labs(
      x = NULL,
      y = "Density",
      color = NULL
    ) +
    theme_classic(base_size = 13) +
    theme(
      axis.text = element_text(color = "black", size = 12),
      axis.title.y = element_text(color = "black", size = 14),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.5),
      
      legend.position = c(0.32, 0.72),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 13),
      
      strip.background = element_rect(
        fill = "#E9EDF3",
        color = NA
      ),
      strip.text = element_text(
        color = "black",
        size = 13
      ),
      
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.5
      ),
      plot.margin = margin(8, 8, 8, 8)
    )
  
  if (facet_species) {
    p <- p +
      facet_wrap(
        ~ Species,
        ncol = 1
      )
  } else {
    p <- p +
      facet_wrap(
        ~ "Distance between ACR and nearest gene"
      )
  }
  
  p
}


# =========================
# 保存图
# =========================

p_combined <- plot_distance_density(
  plot_df,
  facet_species = FALSE
)

p_combined_labeled <- ggdraw(p_combined) +
  draw_label(
    "d",
    x = 0.015,
    y = 0.97,
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 22
  )

ggsave(
  file.path(out_dir, "Fig_distance_ACR_nearest_gene_AB_combined.pdf"),
  p_combined_labeled,
  width = 7.5,
  height = 4.2
)

ggsave(
  file.path(out_dir, "Fig_distance_ACR_nearest_gene_AB_combined.png"),
  p_combined_labeled,
  width = 7.5,
  height = 4.2,
  dpi = 600,
  bg = "white"
)

p_species <- plot_distance_density(
  plot_df,
  facet_species = TRUE
)

p_species_labeled <- ggdraw(p_species) +
  draw_label(
    "d",
    x = 0.015,
    y = 0.97,
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 22
  )

ggsave(
  file.path(out_dir, "Fig_distance_ACR_nearest_gene_AB_by_species.pdf"),
  p_species_labeled,
  width = 7.5,
  height = 6.2
)

ggsave(
  file.path(out_dir, "Fig_distance_ACR_nearest_gene_AB_by_species.png"),
  p_species_labeled,
  width = 7.5,
  height = 6.2,
  dpi = 600,
  bg = "white"
)


# =========================
# 统计结果
# =========================

summary_table <- plot_df %>%
  group_by(Species, Compartment) %>%
  summarise(
    n_ACR = n(),
    median_distance_kb = median(distance_kb, na.rm = TRUE),
    mean_distance_kb = mean(distance_kb, na.rm = TRUE),
    prop_near_gene_1kb = mean(distance_kb <= 1, na.rm = TRUE),
    prop_near_gene_3kb = mean(distance_kb <= 3, na.rm = TRUE),
    prop_distal_10kb = mean(distance_kb > 10, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  summary_table,
  file.path(out_dir, "ACR_distance_AB_compartment_summary.csv"),
  row.names = FALSE
)

wilcox_results <- plot_df %>%
  group_by(Species) %>%
  summarise(
    wilcox_p_value = wilcox.test(distance_kb ~ Compartment)$p.value,
    .groups = "drop"
  )

write.csv(
  wilcox_results,
  file.path(out_dir, "ACR_distance_AB_compartment_wilcox.csv"),
  row.names = FALSE
)

plot_df$near_3kb <- plot_df$distance_kb <= 3

fisher_results <- lapply(levels(plot_df$Species), function(sp) {
  
  sub_df <- plot_df %>% filter(Species == sp)
  
  tab <- table(
    sub_df$Compartment,
    sub_df$near_3kb
  )
  
  ft <- fisher.test(tab)
  
  data.frame(
    Species = sp,
    fisher_p_value = ft$p.value,
    odds_ratio = unname(ft$estimate)
  )
})

fisher_results <- bind_rows(fisher_results)

write.csv(
  fisher_results,
  file.path(out_dir, "ACR_near_3kb_AB_compartment_fisher.csv"),
  row.names = FALSE
)