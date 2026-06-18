suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(stringr)
  library(cowplot)
})

# =========================
# 参数设置
# =========================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop(
    "Usage:\n",
    "Rscript 14_ACR_conserved_specific_radial_plot.R input.tsv [out_prefix] [species1] [species2]\n\n",
    "Input columns:\n",
    "Species\tClass\tRegion\tCount\n\n",
    "Region should be one of: Distal, Genic, Promoter\n",
    "Class should be one of: Conserved, Specific\n"
  )
}

infile <- args[1]
out_prefix <- ifelse(length(args) >= 2, args[2], "ACR_conserved_specific_radial")
species1_name <- ifelse(length(args) >= 3, args[3], NA)
species2_name <- ifelse(length(args) >= 4, args[4], NA)

# =========================
# 读取数据
# =========================

df_raw <- read_tsv(infile, show_col_types = FALSE)

# 兼容不同列名
colnames(df_raw) <- colnames(df_raw) %>%
  str_replace_all("\\s+", "_")

if (!"Species" %in% colnames(df_raw)) {
  stop("Input file must contain column: Species")
}

if (!"Class" %in% colnames(df_raw)) {
  if ("conserv_class" %in% colnames(df_raw)) {
    df_raw <- df_raw %>% rename(Class = conserv_class)
  } else if ("ConservClass" %in% colnames(df_raw)) {
    df_raw <- df_raw %>% rename(Class = ConservClass)
  } else {
    stop("Input file must contain column: Class")
  }
}

if (!"Region" %in% colnames(df_raw)) {
  if ("Annotation" %in% colnames(df_raw)) {
    df_raw <- df_raw %>% rename(Region = Annotation)
  } else if ("annotation_class" %in% colnames(df_raw)) {
    df_raw <- df_raw %>% rename(Region = annotation_class)
  } else if ("Location" %in% colnames(df_raw)) {
    df_raw <- df_raw %>% rename(Region = Location)
  } else {
    stop("Input file must contain column: Region")
  }
}

# 如果没有 Count 列，则认为每一行是一个 ACR，自动计数
if (!"Count" %in% colnames(df_raw)) {
  df_raw <- df_raw %>%
    mutate(Count = 1)
}

# =========================
# 整理数据
# =========================

df <- df_raw %>%
  mutate(
    Species = as.character(Species),
    Class = as.character(Class),
    Region = as.character(Region),
    Count = as.numeric(Count),
    
    Class = case_when(
      str_detect(Class, regex("conserved", ignore_case = TRUE)) ~ "Conserved",
      str_detect(Class, regex("specific", ignore_case = TRUE)) ~ "Specific",
      TRUE ~ Class
    ),
    
    Region = case_when(
      str_detect(Region, regex("distal", ignore_case = TRUE)) ~ "Distal",
      str_detect(Region, regex("genic|gene", ignore_case = TRUE)) ~ "Genic",
      str_detect(Region, regex("promoter|proximal", ignore_case = TRUE)) ~ "Promoter",
      TRUE ~ Region
    )
  ) %>%
  filter(
    !is.na(Species),
    !is.na(Class),
    !is.na(Region),
    !is.na(Count),
    Region %in% c("Distal", "Genic", "Promoter"),
    Class %in% c("Conserved", "Specific")
  ) %>%
  group_by(Species, Class, Region) %>%
  summarise(
    Count = sum(Count, na.rm = TRUE),
    .groups = "drop"
  )

if (is.na(species1_name)) {
  species1_name <- unique(df$Species)[1]
}

if (is.na(species2_name)) {
  species2_name <- unique(df$Species)[2]
}

group_order <- c(
  paste(species2_name, "Conserved"),
  paste(species1_name, "Conserved"),
  paste(species1_name, "Specific"),
  paste(species2_name, "Specific")
)

df <- df %>%
  mutate(
    Group = paste(Species, Class),
    Group = factor(Group, levels = group_order),
    Region = factor(Region, levels = c("Promoter", "Genic", "Distal"))
  ) %>%
  filter(!is.na(Group)) %>%
  complete(
    Group,
    Region,
    fill = list(Count = 0)
  )

# 恢复 Species 和 Class 信息
df <- df %>%
  mutate(
    Group_chr = as.character(Group),
    Species = str_replace(Group_chr, " Conserved$| Specific$", ""),
    Class = case_when(
      str_detect(Group_chr, " Conserved$") ~ "Conserved",
      str_detect(Group_chr, " Specific$") ~ "Specific",
      TRUE ~ NA_character_
    )
  )

write_tsv(
  df,
  paste0(out_prefix, ".plot_data.tsv")
)

# =========================
# 标签数据
# =========================

total_df <- df %>%
  group_by(Group) %>%
  summarise(
    Total = sum(Count),
    .groups = "drop"
  )

max_y <- max(total_df$Total, na.rm = TRUE)

if (!is.finite(max_y) || max_y <= 0) {
  stop("Count values are all zero or invalid.")
}

inner_hole <- max_y * 0.16

label_df <- data.frame(
  Group = factor(group_order, levels = group_order),
  Label = c(
    paste0(species2_name, "\nConserved"),
    paste0(species1_name, "\nConserved"),
    paste0(species1_name, "\nSpecific"),
    paste0(species2_name, "\nSpecific")
  ),
  y = max_y * 1.18
)

# =========================
# 颜色
# =========================

region_cols <- c(
  "Distal" = "#83C7EA",
  "Genic" = "#BFE3A2",
  "Promoter" = "#F7F0A2"
)

# =========================
# 绘图
# =========================

p <- ggplot(
  df,
  aes(
    x = Group,
    y = Count,
    fill = Region
  )
) +
  geom_col(
    width = 0.78,
    color = NA
  ) +
  geom_text(
    data = label_df,
    aes(
      x = Group,
      y = y,
      label = Label
    ),
    inherit.aes = FALSE,
    size = 3.2,
    fontface = "bold",
    lineheight = 0.9
  ) +
  scale_fill_manual(
    values = region_cols,
    breaks = c("Distal", "Genic", "Promoter"),
    name = NULL
  ) +
  scale_y_continuous(
    limits = c(-inner_hole, max_y * 1.25),
    breaks = pretty(c(0, max_y), n = 3),
    labels = scales::comma
  ) +
  coord_polar(
    theta = "x",
    start = -pi / 4,
    direction = -1,
    clip = "off"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(
      color = "grey80",
      linetype = "dashed",
      linewidth = 0.45
    ),
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(
      color = "black",
      size = 8,
      face = "bold"
    ),
    legend.position = "top",
    legend.text = element_text(size = 10),
    plot.margin = margin(20, 35, 20, 35)
  )

p_labeled <- cowplot::ggdraw(p) +
  cowplot::draw_label(
    "f",
    x = 0.02,
    y = 0.98,
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 22
  )

print(p_labeled)

# =========================
# 保存
# =========================

ggsave(
  filename = paste0(out_prefix, ".radial_barplot.pdf"),
  plot = p_labeled,
  width = 6,
  height = 6,
  units = "in"
)

ggsave(
  filename = paste0(out_prefix, ".radial_barplot.png"),
  plot = p_labeled,
  width = 6,
  height = 6,
  units = "in",
  dpi = 600,
  bg = "white"
)