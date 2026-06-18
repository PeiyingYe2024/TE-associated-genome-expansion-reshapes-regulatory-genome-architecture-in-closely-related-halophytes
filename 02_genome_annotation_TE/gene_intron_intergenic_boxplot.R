library(ggplot2)
library(dplyr)
library(stringr)
library(gridExtra)

# =========================
# 0. 参数设置
# =========================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop(
    "Usage:\n",
    "Rscript plot_gff3_gene_intron_intergenic_boxplot.R species1.gff3 species2.gff3 \"H. strobilaceum\" \"K. cuspidatum\"\n"
  )
}

gff1 <- args[1]
gff2 <- args[2]
sp1_name <- args[3]
sp2_name <- args[4]

out_prefix <- ifelse(length(args) >= 5, args[5], "gff3_length_boxplot")

species_order <- c(sp1_name, sp2_name)

species_cols <- c(
  "#1FA4B8",
  "#F2B21A"
)
names(species_cols) <- species_order


# =========================
# 1. 读取 GFF3
# =========================

read_gff3 <- function(gff_file, species_name) {
  
  df <- read.delim(
    gff_file,
    header = FALSE,
    comment.char = "#",
    sep = "\t",
    stringsAsFactors = FALSE,
    quote = ""
  )
  
  if (ncol(df) < 9) {
    stop("GFF3 文件列数不足 9 列：", gff_file)
  }
  
  colnames(df)[1:9] <- c(
    "seqid", "source", "type", "start", "end",
    "score", "strand", "phase", "attribute"
  )
  
  df <- df %>%
    mutate(
      Species = species_name,
      start = as.numeric(start),
      end = as.numeric(end),
      length = end - start + 1
    ) %>%
    filter(!is.na(start), !is.na(end), end >= start)
  
  return(df)
}

extract_attr <- function(x, key) {
  pattern <- paste0("(^|;)", key, "=([^;]+)")
  m <- str_match(x, pattern)
  m[, 3]
}

gff1_df <- read_gff3(gff1, sp1_name)
gff2_df <- read_gff3(gff2, sp2_name)

gff_all <- bind_rows(gff1_df, gff2_df)


# =========================
# 2. Gene length
# =========================

gene_df <- gff_all %>%
  filter(type == "gene") %>%
  mutate(
    ID = extract_attr(attribute, "ID")
  ) %>%
  filter(!is.na(ID)) %>%
  transmute(
    Species,
    Feature = "Gene length",
    Length = length
  )

if (nrow(gene_df) == 0) {
  message("没有检测到 gene 行，将使用 mRNA 行计算 Gene length。")
  
  gene_df <- gff_all %>%
    filter(type %in% c("mRNA", "transcript")) %>%
    mutate(
      ID = extract_attr(attribute, "ID")
    ) %>%
    filter(!is.na(ID)) %>%
    transmute(
      Species,
      Feature = "Gene length",
      Length = length
    )
}


# =========================
# 3. Intron length
# =========================

exon_df <- gff_all %>%
  filter(type == "exon") %>%
  mutate(
    Parent = extract_attr(attribute, "Parent")
  ) %>%
  filter(!is.na(Parent)) %>%
  tidyr::separate_rows(Parent, sep = ",") %>%
  arrange(Species, seqid, Parent, start, end)

intron_df <- exon_df %>%
  group_by(Species, seqid, Parent) %>%
  arrange(start, end, .by_group = TRUE) %>%
  mutate(
    next_start = lead(start),
    intron_start = end + 1,
    intron_end = next_start - 1,
    intron_length = intron_end - intron_start + 1
  ) %>%
  ungroup() %>%
  filter(!is.na(intron_length), intron_length > 0) %>%
  transmute(
    Species,
    Feature = "Intron length",
    Length = intron_length
  )


# =========================
# 4. Intergenic region length
# =========================

gene_region_df <- gff_all %>%
  filter(type == "gene") %>%
  mutate(
    ID = extract_attr(attribute, "ID")
  ) %>%
  filter(!is.na(ID)) %>%
  group_by(Species, seqid, ID) %>%
  summarise(
    start = min(start),
    end = max(end),
    .groups = "drop"
  )

if (nrow(gene_region_df) == 0) {
  gene_region_df <- gff_all %>%
    filter(type %in% c("mRNA", "transcript")) %>%
    mutate(
      ID = extract_attr(attribute, "ID")
    ) %>%
    filter(!is.na(ID)) %>%
    group_by(Species, seqid, ID) %>%
    summarise(
      start = min(start),
      end = max(end),
      .groups = "drop"
    )
}

intergenic_df <- gene_region_df %>%
  arrange(Species, seqid, start, end) %>%
  group_by(Species, seqid) %>%
  mutate(
    next_start = lead(start),
    intergenic_length = next_start - end - 1
  ) %>%
  ungroup() %>%
  filter(!is.na(intergenic_length), intergenic_length > 0) %>%
  transmute(
    Species,
    Feature = "Intergenic region length",
    Length = intergenic_length
  )


# =========================
# 5. 合并数据并输出
# =========================

plot_df <- bind_rows(
  gene_df,
  intron_df,
  intergenic_df
) %>%
  mutate(
    Species = factor(Species, levels = species_order),
    Feature = factor(
      Feature,
      levels = c(
        "Gene length",
        "Intron length",
        "Intergenic region length"
      )
    )
  ) %>%
  filter(!is.na(Length), Length > 0)

write.table(
  plot_df,
  file = paste0(out_prefix, ".length_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# =========================
# 6. 显著性函数
# =========================

get_sig_label <- function(p) {
  if (is.na(p)) {
    return("ns")
  } else if (p < 0.001) {
    return("***")
  } else if (p < 0.01) {
    return("**")
  } else if (p < 0.05) {
    return("*")
  } else {
    return("ns")
  }
}

stat_df <- plot_df %>%
  group_by(Feature) %>%
  summarise(
    p_value = wilcox.test(
      Length[Species == sp1_name],
      Length[Species == sp2_name]
    )$p.value,
    sig = get_sig_label(p_value),
    y_pos = max(Length, na.rm = TRUE) * 1.35,
    y_line = max(Length, na.rm = TRUE) * 1.20,
    .groups = "drop"
  )

write.table(
  stat_df,
  file = paste0(out_prefix, ".wilcox_test.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# =========================
# 7. 单图绘制函数
# =========================

plot_one <- function(feature_name, ylab_text, panel_label) {
  
  df1 <- plot_df %>%
    filter(Feature == feature_name)
  
  st1 <- stat_df %>%
    filter(Feature == feature_name)
  
  ggplot(df1, aes(x = Species, y = Length, fill = Species)) +
    geom_boxplot(
      width = 0.55,
      outlier.shape = NA,
      linewidth = 0.45
    ) +
    scale_fill_manual(values = species_cols) +
    scale_y_log10(
      labels = scales::comma,
      expand = expansion(mult = c(0.05, 0.18))
    ) +
    annotation_logticks(
      sides = "l",
      linewidth = 0.35
    ) +
    geom_segment(
      data = st1,
      aes(
        x = 1,
        xend = 2,
        y = y_line,
        yend = y_line
      ),
      inherit.aes = FALSE,
      linewidth = 0.45
    ) +
    geom_text(
      data = st1,
      aes(
        x = 1.5,
        y = y_pos,
        label = sig
      ),
      inherit.aes = FALSE,
      size = 4,
      fontface = "bold"
    ) +
    labs(
      x = NULL,
      y = ylab_text
    ) +
    annotate(
      "text",
      x = 0.55,
      y = Inf,
      label = panel_label,
      hjust = 0,
      vjust = 1.35,
      size = 7
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        angle = 25,
        hjust = 1,
        vjust = 1,
        face = "italic",
        color = "black"
      ),
      axis.text.y = element_text(color = "black"),
      axis.title.y = element_text(color = "black"),
      plot.margin = margin(8, 8, 8, 8)
    )
}


# =========================
# 8. 绘图
# =========================

p1 <- plot_one(
  feature_name = "Gene length",
  ylab_text = "Gene Length (bp)",
  panel_label = "d"
)

p2 <- plot_one(
  feature_name = "Intron length",
  ylab_text = "Intron Length (bp)",
  panel_label = "e"
)

p3 <- plot_one(
  feature_name = "Intergenic region length",
  ylab_text = "Intergenic region Length (bp)",
  panel_label = "f"
)

pdf(
  file = paste0(out_prefix, ".gene_intron_intergenic_boxplot.pdf"),
  width = 9,
  height = 4
)

gridExtra::grid.arrange(
  p1,
  p2,
  p3,
  ncol = 3
)

dev.off()

ggsave(
  filename = paste0(out_prefix, ".gene_length_boxplot.pdf"),
  plot = p1,
  width = 3,
  height = 4
)

ggsave(
  filename = paste0(out_prefix, ".intron_length_boxplot.pdf"),
  plot = p2,
  width = 3,
  height = 4
)

ggsave(
  filename = paste0(out_prefix, ".intergenic_region_length_boxplot.pdf"),
  plot = p3,
  width = 3,
  height = 4
)