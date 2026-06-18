library(readxl)
library(ggplot2)

#先在excel里通过公式计算好结果
setwd("E:/盐节木/ltr插入时间")
ltr_identity_classification <- read_excel("ltr插入时间.xlsx", 
                                          sheet = "kcus-copia")
ggplot(ltr_identity_classification, aes(x = MYA)) +
  geom_histogram(
    binwidth  = 0.06,
    fill      = "#eaa318",
    linewidth = 0.15,   # 代替 size
    alpha     = 0.7
  ) +
  labs(
    x = "LTR insertion time (Mya)",
    y = "Copy number"
  ) +
  theme(
    panel.background = element_blank(),          # 面板透明
    plot.background  = element_blank(),          # 整体背景透明
    axis.text        = element_text(color = "black"),
    axis.title       = element_text(color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    strip.background = element_blank(),
    strip.text       = element_text(color = "black"),
    axis.line        = element_line(color = "black")  # ★ 添加坐标轴线
    # 如果只想要某一条轴线，可以用：
    # axis.line.x = element_line(color = "black"),
    # axis.line.y = element_line(color = "black")
  ) +
  scale_x_continuous(limits = c(0, 8)) +
  scale_y_continuous(limits = c(0, 1500))  
