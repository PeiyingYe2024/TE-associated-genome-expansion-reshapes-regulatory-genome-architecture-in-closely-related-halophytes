library(ggplot2)
library(dplyr)
library(readr)
library(stringr)

# =========================
# 参数设置
# =========================

infile <- args[1]
out_prefix <- ifelse(length(args) >= 2, args[2], "GO_enrichment_bubble")
topN <- ifelse(length(args) >= 3, as.numeric(args[3]), 20)


# =========================
# 读取文件
# =========================

if (grepl("\\.csv$", infile, ignore.case = TRUE)) {
  df <- read_csv(infile, show_col_types = FALSE)
} else {
  df <- read_tsv(infile, show_col_types = FALSE)
}

colnames(df) <- trimws(colnames(df))


# =========================
# 自动识别列名
# =========================

term_col_candidates <- c(
  "RepresentativeTerm",
  "Term",
  "Description",
  "GO.Term",
  "GO_Term"
)

count_col_candidates <- c(
  "Significant",
  "Count",
  "Gene.Count",
  "Gene_Count",
  "Annotated"
)

p_col_candidates <- c(
  "Fisher.p",
  "p.value",
  "pvalue",
  "P.Value",
  "PValue",
  "p_value"
)

term_col <- term_col_candidates[term_col_candidates %in% colnames(df)][1]
count_col <- count_col_candidates[count_col_candidates %in% colnames(df)][1]
p_col <- p_col_candidates[p_col_candidates %in% colnames(df)][1]

if (is.na(term_col)) {
  stop("Cannot find GO term column.")
}

if (is.na(count_col)) {
  stop("Cannot find gene count column.")
}

if (is.na(p_col)) {
  stop("Cannot find p-value column.")
}


# =========================
# 数据整理
# =========================

plot_data <- df %>%
  mutate(
    Description = as.character(.data[[term_col]]),
    Count = as.numeric(.data[[count_col]]),
    p_numeric = as.numeric(as.character(.data[[p_col]])),
    log_p = -log10(pmax(p_numeric, .Machine$double.xmin))
  ) %>%
  filter(
    !is.na(Description),
    Description != "",
    !is.na(Count),
    !is.na(p_numeric),
    is.finite(log_p)
  ) %>%
  arrange(p_numeric) %>%
  slice_head(n = topN) %>%
  mutate(
    Description = str_wrap(Description, width = 45),
    Description = factor(
      Description,
      levels = rev(unique(Description))
    )
  )

write.table(
  plot_data,
  file = paste0(out_prefix, ".plot_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# =========================
# 绘图
# =========================

p <- ggplot(
  plot_data,
  aes(
    x = Count,
    y = Description
  )
) +
  geom_point(
    aes(
      size = Count,
      color = log_p
    ),
    alpha = 0.9
  ) +
  scale_color_gradientn(
    colors = c(
      "#d3d3d3",
      "#a8dadc",
      "#f4a261",
      "#e76f51"
    ),
    name = "-log10(Fisher P)"
  ) +
  scale_size(
    range = c(3, 8),
    name = "Gene Count"
  ) +
  labs(
    x = "Gene Count",
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      color = "black",
      size = 11
    ),
    axis.text.y = element_text(
      color = "black",
      size = 10
    ),
    axis.title.x = element_text(
      color = "black",
      size = 12
    ),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    )
  )

print(p)


# =========================
# 保存
# =========================

ggsave(
  filename = paste0(out_prefix, ".GO_bubble.pdf"),
  plot = p,
  width = 6.5,
  height = 6,
  units = "in"
)