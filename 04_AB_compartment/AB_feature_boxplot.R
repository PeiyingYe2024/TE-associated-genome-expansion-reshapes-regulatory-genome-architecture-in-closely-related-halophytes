library(ggplot2)
library(dplyr)
library(readr)
library(patchwork)

# =========================
# 参数设置
# =========================

args <- commandArgs(trailingOnly = TRUE)
infile <- args[1]
out_prefix <- ifelse(length(args) >= 2, args[2], "AB_feature_four_panels")

# =========================
# 读取数据
# =========================

df <- read_tsv(infile, show_col_types = FALSE)

need_cols <- c("Species", "Compartment", "Feature", "Value")
miss_cols <- setdiff(need_cols, colnames(df))

if (length(miss_cols) > 0) {
  stop(
    "Input file is missing columns: ",
    paste(miss_cols, collapse = ", ")
  )
}

df <- df %>%
  mutate(
    Species = as.character(Species),
    Compartment = as.character(Compartment),
    Feature = as.character(Feature),
    Value = as.numeric(Value)
  ) %>%
  filter(
    !is.na(Species),
    !is.na(Compartment),
    !is.na(Feature),
    !is.na(Value)
  )

# =========================
# 因子顺序
# =========================

species_order <- unique(df$Species)

feature_order <- c(
  "Gene density",
  "TE density",
  "Expression Level",
  "Methylation Level"
)

df <- df %>%
  mutate(
    Species = factor(Species, levels = species_order),
    Compartment = factor(Compartment, levels = c("A", "B")),
    Feature = factor(Feature, levels = feature_order)
  ) %>%
  filter(!is.na(Feature))

# =========================
# 构建 x 轴位置
# 每个物种两个箱线图：A、B
# 物种之间用虚线分隔
# =========================

df <- df %>%
  mutate(
    x_pos = case_when(
      Species == species_order[1] & Compartment == "A" ~ 1,
      Species == species_order[1] & Compartment == "B" ~ 2,
      Species == species_order[2] & Compartment == "A" ~ 4,
      Species == species_order[2] & Compartment == "B" ~ 5
    )
  )

# =========================
# 颜色
# =========================

compartment_cols <- c(
  "A" = "#D97904",
  "B" = "#087C91"
)

# =========================
# 显著性计算
# 每个 Feature 内，每个 Species 比较 A vs B
# =========================

get_sig <- function(p) {
  if (is.na(p)) {
    "ns"
  } else if (p < 0.0001) {
    "****"
  } else if (p < 0.001) {
    "***"
  } else if (p < 0.01) {
    "**"
  } else if (p < 0.05) {
    "*"
  } else {
    "ns"
  }
}

stat_df <- df %>%
  group_by(Feature, Species) %>%
  summarise(
    p_value = tryCatch(
      wilcox.test(
        Value[Compartment == "A"],
        Value[Compartment == "B"]
      )$p.value,
      error = function(e) NA_real_
    ),
    y_max = max(Value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    sig = sapply(p_value, get_sig),
    x_start = ifelse(Species == species_order[1], 1, 4),
    x_end   = ifelse(Species == species_order[1], 2, 5),
    x_mid   = (x_start + x_end) / 2,
    y_line  = y_max * 1.08,
    y_text  = y_max * 1.13
  )

write_tsv(
  stat_df,
  paste0(out_prefix, ".wilcox_test.tsv")
)

# =========================
# 单图函数
# =========================

plot_one <- function(feature_name, panel_label, ylab_text) {
  
  plot_df <- df %>%
    filter(Feature == feature_name)
  
  st <- stat_df %>%
    filter(Feature == feature_name)
  
  ggplot(
    plot_df,
    aes(
      x = x_pos,
      y = Value,
      fill = Compartment
    )
  ) +
    geom_boxplot(
      width = 0.72,
      outlier.shape = NA,
      linewidth = 0.35
    ) +
    geom_vline(
      xintercept = 3,
      linetype = "dotted",
      linewidth = 0.6,
      color = "black",
      alpha = 0.75
    ) +
    geom_segment(
      data = st,
      aes(
        x = x_start,
        xend = x_end,
        y = y_line,
        yend = y_line
      ),
      inherit.aes = FALSE,
      linewidth = 0.4
    ) +
    geom_text(
      data = st,
      aes(
        x = x_mid,
        y = y_text,
        label = sig
      ),
      inherit.aes = FALSE,
      size = 3.2,
      fontface = "bold"
    ) +
    scale_fill_manual(values = compartment_cols) +
    scale_x_continuous(
      breaks = c(1.5, 4.5),
      labels = species_order,
      expand = expansion(mult = c(0.08, 0.08))
    ) +
    labs(
      x = NULL,
      y = ylab_text
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = panel_label,
      hjust = -0.2,
      vjust = 1.2,
      size = 7,
      fontface = "bold"
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        angle = 15,
        hjust = 0.5,
        face = "italic",
        color = "black"
      ),
      axis.text.y = element_text(color = "black"),
      axis.title.y = element_text(color = "black"),
      plot.margin = margin(8, 8, 8, 8)
    )
}

# =========================
# 绘图
# =========================

p_gene <- plot_one(
  feature_name = "Gene density",
  panel_label = "b",
  ylab_text = "Gene density"
)

p_te <- plot_one(
  feature_name = "TE density",
  panel_label = "c",
  ylab_text = "TE density"
)

p_expr <- plot_one(
  feature_name = "Expression Level",
  panel_label = "d",
  ylab_text = "Expression Level"
)

p_meth <- plot_one(
  feature_name = "Methylation Level",
  panel_label = "e",
  ylab_text = "Methylation Level"
)

p_all <- p_gene + p_te + p_expr + p_meth +
  plot_layout(ncol = 4)

print(p_all)

# =========================
# 保存
# =========================

ggsave(
  filename = paste0(out_prefix, ".four_panels.pdf"),
  plot = p_all,
  width = 11,
  height = 3.6,
  units = "in"
)

ggsave(
  filename = paste0(out_prefix, ".four_panels.png"),
  plot = p_all,
  width = 11,
  height = 3.6,
  units = "in",
  dpi = 300
)

write_tsv(
  df,
  paste0(out_prefix, ".plot_data.tsv")
)