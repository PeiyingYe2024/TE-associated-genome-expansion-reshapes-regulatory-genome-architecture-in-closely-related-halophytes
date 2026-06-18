library(tidyverse)
library(stringr)
library(ggplot2)
library(cowplot)

# =========================
# 参数设置
# =========================

input_dir <- "input/HOMER_motif"
out_dir <- "output/HOMER_motif"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

topN <- 10
out_prefix <- file.path(out_dir, "Figure_Motif_Bubble_three_blocks")

go_files <- list(
  "Hstr_Conserved" = file.path(input_dir, "HOMER_Hstr_Conserved", "knownResults.txt"),
  "Hstr_Specific"  = file.path(input_dir, "HOMER_Hstr_Specific",  "knownResults.txt"),
  "Kcus_Conserved" = file.path(input_dir, "HOMER_Kcus_Conserved", "knownResults.txt"),
  "Kcus_Specific"  = file.path(input_dir, "HOMER_Kcus_Specific",  "knownResults.txt")
)

block_order <- c(
  "Hstr Specific",
  "Conserved",
  "Kcus Specific"
)

# =========================
# 读取 HOMER knownResults
# =========================

read_homer <- function(file_path, group_label) {
  
  if (!file.exists(file_path)) {
    warning(paste("File not found:", file_path))
    return(NULL)
  }
  
  df <- read.delim(
    file_path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  cn <- colnames(df)
  
  p_col <- cn[str_detect(cn, regex("^P[- ]?value$", ignore_case = TRUE))][1]
  if (is.na(p_col)) {
    p_col <- cn[str_detect(cn, regex("P[- ]?value", ignore_case = TRUE))][1]
  }
  
  q_col <- cn[str_detect(cn, regex("q[- ]?value", ignore_case = TRUE))][1]
  
  tgt_col <- cn[str_detect(cn, regex("% of Target", ignore_case = TRUE))][1]
  if (is.na(tgt_col)) {
    tgt_col <- cn[str_detect(cn, regex("Target.*Motif|Target Sequences", ignore_case = TRUE))][1]
  }
  
  if (is.na(p_col) || is.na(tgt_col)) {
    stop(
      "Cannot identify required columns in: ", file_path, "\n",
      "Column names are: ", paste(cn, collapse = " | ")
    )
  }
  
  df %>%
    transmute(
      RawGroup = group_label,
      Motif.Name = .data[[cn[1]]],
      P.value = as.numeric(.data[[p_col]]),
      Q.value = if (!is.na(q_col)) as.numeric(.data[[q_col]]) else NA_real_,
      Target.Pct = as.numeric(str_remove(as.character(.data[[tgt_col]]), "%"))
    ) %>%
    mutate(
      temp_name = str_split(Motif.Name, "/", simplify = TRUE)[, 1],
      extracted = str_extract(temp_name, "\\([^)]+\\)"),
      clean_name = str_remove_all(extracted, "[\\(\\)]"),
      Motif.Short = ifelse(is.na(clean_name), temp_name, clean_name),
      score = ifelse(!is.na(Q.value), Q.value, P.value),
      LogScore = -log10(score + 1e-300),
      Block = case_when(
        RawGroup == "Hstr_Specific" ~ "Hstr Specific",
        RawGroup == "Kcus_Specific" ~ "Kcus Specific",
        RawGroup %in% c("Hstr_Conserved", "Kcus_Conserved") ~ "Conserved",
        TRUE ~ RawGroup
      )
    ) %>%
    filter(
      !is.na(Motif.Short),
      Motif.Short != "",
      !is.na(score),
      !is.na(Target.Pct),
      is.finite(LogScore)
    ) %>%
    group_by(Block, Motif.Short) %>%
    slice_min(order_by = score, n = 1, with_ties = FALSE) %>%
    ungroup()
}

all_data <- imap_dfr(go_files, read_homer)

# =========================
# 每个区域取 Top motif
# =========================

top_data <- all_data %>%
  filter(Block %in% block_order) %>%
  group_by(Block) %>%
  arrange(score, .by_group = TRUE) %>%
  slice_head(n = topN) %>%
  ungroup() %>%
  group_by(Block, Motif.Short) %>%
  slice_min(order_by = score, n = 1, with_ties = FALSE) %>%
  ungroup()

# =========================
# 构建横坐标
# =========================

plot_data <- top_data %>%
  mutate(Block = factor(Block, levels = block_order)) %>%
  arrange(Block, score) %>%
  group_by(Block) %>%
  mutate(x_in_block = row_number()) %>%
  ungroup()

block_sizes <- plot_data %>%
  count(Block, name = "n") %>%
  mutate(Block = factor(Block, levels = block_order)) %>%
  arrange(Block) %>%
  mutate(
    x_start = lag(cumsum(n), default = 0) + 1,
    x_end = cumsum(n),
    x_mid = (x_start + x_end) / 2
  )

plot_data <- plot_data %>%
  left_join(
    block_sizes %>% select(Block, x_start),
    by = "Block"
  ) %>%
  mutate(
    x = x_start + x_in_block - 1,
    y = 1
  )

sep_df <- block_sizes %>%
  arrange(Block) %>%
  slice(1:(n() - 1)) %>%
  mutate(x_sep = x_end + 0.5)

top_bar_df <- block_sizes %>%
  mutate(
    ymin = 1.47,
    ymax = 1.78,
    Label = case_when(
      Block == "Hstr Specific" ~ "H. strobilaceum\nSpecific ACR Genes",
      Block == "Conserved" ~ "Conserved ACR Genes",
      Block == "Kcus Specific" ~ "K. cuspidatum\nSpecific ACR Genes"
    ),
    Fill = case_when(
      Block == "Hstr Specific" ~ "#25A5BB",
      Block == "Conserved" ~ "#70B85F",
      Block == "Kcus Specific" ~ "#F2B21A"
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

p <- ggplot() +
  
  geom_rect(
    data = top_bar_df,
    aes(
      xmin = x_start - 0.5,
      xmax = x_end + 0.5,
      ymin = ymin,
      ymax = ymax,
      fill = Fill
    ),
    color = NA
  ) +
  
  geom_text(
    data = top_bar_df,
    aes(
      x = x_mid,
      y = (ymin + ymax) / 2,
      label = Label
    ),
    color = "white",
    size = 3.2,
    fontface = "bold",
    lineheight = 0.9
  ) +
  
  scale_fill_identity() +
  
  geom_vline(
    data = sep_df,
    aes(xintercept = x_sep),
    linetype = "dotted",
    linewidth = 0.6,
    color = "black",
    alpha = 0.75
  ) +
  
  geom_point(
    data = plot_data,
    aes(
      x = x,
      y = y,
      size = Target.Pct,
      color = LogScore
    ),
    alpha = 0.95
  ) +
  
  scale_size_continuous(
    range = c(3, 9),
    breaks = c(10, 20, 30, 40, 50),
    name = NULL
  ) +
  
  scale_color_gradientn(
    colours = c(
      "#4E79A7",
      "#E2C04F",
      "#F0A23A",
      "#B13A2B"
    ),
    name = NULL
  ) +
  
  scale_x_continuous(
    breaks = plot_data$x,
    labels = plot_data$Motif.Short,
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  
  scale_y_continuous(
    limits = c(0.55, 1.90),
    expand = c(0, 0)
  ) +
  
  guides(
    size = guide_legend(
      title = NULL,
      direction = "horizontal",
      override.aes = list(color = "black"),
      order = 1
    ),
    color = guide_colorbar(
      title = NULL,
      direction = "horizontal",
      barwidth = 4.5,
      barheight = 0.35,
      order = 2
    )
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    
    axis.text.x = element_text(
      angle = 80,
      hjust = 1,
      vjust = 1,
      color = "black",
      face = "bold",
      size = 10
    ),
    
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.ticks.x = element_line(color = "black", linewidth = 0.4),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),
    
    legend.position = "top",
    legend.box = "horizontal",
    legend.justification = "center",
    legend.margin = margin(0, 0, 0, 0),
    legend.spacing.x = unit(0.3, "cm"),
    
    plot.margin = margin(8, 8, 18, 8)
  )

p_labeled <- cowplot::ggdraw(p) +
  cowplot::draw_label(
    "g",
    x = 0.015,
    y = 0.98,
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 20
  )

print(p_labeled)

ggsave(
  filename = paste0(out_prefix, ".pdf"),
  plot = p_labeled,
  width = 8.5,
  height = 3.2,
  units = "in"
)