library(ggplot2)
library(dplyr)

# =========================
# 参数设置
# =========================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop(
    "Usage:\n",
    "Rscript 08_TE_density_two_species_plot.R species1.out species2.out \"H. strobilaceum\" \"K. cuspidatum\" [out_prefix]\n"
  )
}

file1 <- args[1]
file2 <- args[2]
sp1_name <- args[3]
sp2_name <- args[4]

out_prefix <- ifelse(length(args) >= 5, args[5], "two_species_density")

# =========================
# 读取文件
# =========================

df1 <- read.table(
  file1,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

df2 <- read.table(
  file2,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

df1$Species <- sp1_name
df2$Species <- sp2_name

df <- rbind(df1, df2)

# =========================
# 数据整理
# =========================

df$Tbin <- as.numeric(df$Tbin)
df$sum <- as.numeric(df$sum)

df <- df %>%
  filter(
    !is.na(Tbin),
    !is.na(sum),
    !is.na(pos)
  )

df$pos2 <- ifelse(
  df$pos == "upstream",
  -1 * (201 - df$Tbin),
  df$Tbin - 200
)

df$Species <- factor(
  df$Species,
  levels = c(sp1_name, sp2_name)
)

# =========================
# 颜色设置
# =========================

species_colors <- c(
  "#008FB3",
  "#E69F00"
)

names(species_colors) <- c(sp1_name, sp2_name)

# =========================
# 保存绘图数据
# =========================

write.table(
  df,
  file = paste0(out_prefix, ".plot_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# =========================
# 绘图
# =========================

p <- ggplot(
  df,
  aes(
    x = pos2,
    y = sum,
    color = Species
  )
) +
  geom_line(linewidth = 1.1) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "black",
    linewidth = 0.4
  ) +
  scale_color_manual(values = species_colors) +
  scale_x_continuous(
    breaks = seq(-200, 200, 50),
    labels = c(
      "-2kb", "-1.5kb", "-1kb", "-0.5kb",
      "TSS/TES",
      "0.5kb", "1kb", "1.5kb", "2kb"
    )
  ) +
  labs(
    x = "Distance from gene",
    y = "Mean TE coverage",
    color = "Species"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(color = "black", size = 10),
    axis.text.y = element_text(color = "black", size = 10),
    axis.title = element_text(color = "black", size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

print(p)

# =========================
# 保存图片
# =========================

ggsave(
  filename = paste0(out_prefix, ".pdf"),
  plot = p,
  width = 6,
  height = 4.5,
  units = "in"
)