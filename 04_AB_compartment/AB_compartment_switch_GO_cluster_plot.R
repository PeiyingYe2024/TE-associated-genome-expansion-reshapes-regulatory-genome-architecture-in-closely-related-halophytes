library(ggplot2)
library(dplyr)
library(tidyr)
library(ggforce)
library(ggnewscale)
library(scales)
library(grid)
library(igraph)
library(GOSemSim)
library(GO.db)
library(purrr)
library(readxl)
library(stringr)

# =========================
# 参数设置
# =========================

args <- commandArgs(trailingOnly = TRUE)

input_dir <- ifelse(length(args) >= 1, args[1], "input/GOcluster")
outdir    <- ifelse(length(args) >= 2, args[2], "output/GOcluster")
topN      <- ifelse(length(args) >= 3, as.numeric(args[3]), 10)

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

show_GO_label <- TRUE
show_cluster_label <- TRUE

node_spacing_factor <- 2.2
circle_radius_factor <- 0.060
label_offset_factor <- 0

hstr_low_color <- "#D8F1F5"
hstr_high_color <- "#3FB0C8"

kcus_low_color <- "#FDE9B8"
kcus_high_color <- "#E39A00"


# =========================
# 读取 GO 富集文件
# =========================

files <- list.files(
  path = input_dir,
  pattern = "^(A2A|A2B|B2A|B2B)_(hstr|kcus)\\.xlsx$",
  full.names = TRUE,
  ignore.case = TRUE
)

file_map <- data.frame(
  filepath = files,
  file = basename(files),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    AB_class = sub("^(A2A|A2B|B2A|B2B)_.*$", "\\1", file, ignore.case = TRUE),
    Species2 = ifelse(grepl("_kcus\\.xlsx$", file, ignore.case = TRUE), "Kcus", "Hstr"),
    Group = paste(Species2, AB_class, sep = "_")
  ) %>%
  dplyr::mutate(
    AB_class = factor(AB_class, levels = c("A2A", "A2B", "B2A", "B2B")),
    Species2 = factor(Species2, levels = c("Hstr", "Kcus")),
    Group = as.character(Group)
  ) %>%
  dplyr::arrange(AB_class, Species2)

print(file_map)
cat("识别到文件数量：", nrow(file_map), "\n")

if (nrow(file_map) == 0) {
  stop("没有识别到 GO 富集 xlsx 文件，请检查 input_dir 和文件名。")
}


# =========================
# 读取单个 GO 富集表
# =========================

parse_num <- function(x) {
  suppressWarnings(as.numeric(gsub(",", "", trimws(as.character(x)))))
}

read_go_file <- function(filepath, file, AB_class, Species2, Group) {
  
  df <- readxl::read_excel(
    path = filepath,
    sheet = 1,
    .name_repair = "minimal"
  ) %>%
    as.data.frame()
  
  names(df) <- trimws(names(df))
  names(df) <- gsub("^\ufeff", "", names(df))
  df <- df[, !(is.na(names(df)) | names(df) == ""), drop = FALSE]
  
  need_cols <- c(
    "GO.ID", "Term", "Annotated", "Significant",
    "Expected", "Fisher.p", "adjust.p"
  )
  
  miss_cols <- setdiff(need_cols, names(df))
  
  if (length(miss_cols) > 0) {
    stop(
      "文件缺少必要列：", file, "\n",
      "缺少列：", paste(miss_cols, collapse = ", "), "\n",
      "实际列名：", paste(names(df), collapse = " | ")
    )
  }
  
  df$Row_in_file <- seq_len(nrow(df))
  
  df %>%
    dplyr::transmute(
      GO.ID = gsub("[[:space:]\u00A0]+", "", as.character(.data[["GO.ID"]])),
      Term = as.character(.data[["Term"]]),
      Annotated = parse_num(.data[["Annotated"]]),
      Significant = parse_num(.data[["Significant"]]),
      Expected = parse_num(.data[["Expected"]]),
      Fisher.p = parse_num(.data[["Fisher.p"]]),
      adjust.p = parse_num(.data[["adjust.p"]]),
      logP = -log10(pmax(Fisher.p, .Machine$double.xmin)),
      AB_class = as.character(AB_class),
      Species2 = as.character(Species2),
      Group = as.character(Group),
      Source_file = as.character(file),
      Row_in_file = Row_in_file
    )
}

go_all <- purrr::pmap_dfr(
  file_map,
  function(filepath, file, AB_class, Species2, Group) {
    read_go_file(filepath, file, AB_class, Species2, Group)
  }
)

cat("读取到 GO 富集记录数：", nrow(go_all), "\n")


# =========================
# 每个表取前 topN 个 GO，再补回这些 GO 在所有表中的出现情况
# =========================

go_top10_seed <- go_all %>%
  dplyr::group_by(Source_file, Group) %>%
  dplyr::arrange(Row_in_file, .by_group = TRUE) %>%
  dplyr::slice_head(n = topN) %>%
  dplyr::ungroup()

selected_go_ids <- unique(go_top10_seed$GO.ID)

go_plot <- go_all %>%
  dplyr::filter(GO.ID %in% selected_go_ids) %>%
  dplyr::group_by(GO.ID, Source_file, Group, Species2, AB_class) %>%
  dplyr::arrange(Row_in_file, .by_group = TRUE) %>%
  dplyr::slice_head(n = 1) %>%
  dplyr::ungroup()

cat("用于绘图的记录数：", nrow(go_plot), "\n")
cat("用于绘图的非重复 GO term 数：", dplyr::n_distinct(go_plot$GO.ID), "\n")

if (nrow(go_plot) == 0) {
  stop("go_plot 为空，请检查 GO 富集文件。")
}


# =========================
# GO 语义相似性网络
# =========================

go_ids <- unique(go_plot$GO.ID)

semData <- GOSemSim::godata(
  ont = "BP",
  computeIC = FALSE
)

sim_mat <- GOSemSim::mgoSim(
  GO1 = go_ids,
  GO2 = go_ids,
  semData = semData,
  measure = "Wang",
  combine = NULL
)

sim_mat[is.na(sim_mat)] <- 0

sim_cutoff <- 0.45

edge_df <- as.data.frame(as.table(sim_mat), stringsAsFactors = FALSE) %>%
  dplyr::rename(
    from = Var1,
    to = Var2,
    similarity = Freq
  ) %>%
  dplyr::filter(
    from != to,
    similarity >= sim_cutoff
  ) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    pair = paste(sort(c(from, to)), collapse = "__")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::distinct(pair, .keep_all = TRUE) %>%
  dplyr::select(-pair)

if (nrow(edge_df) == 0) {
  
  sim_cutoff <- 0.35
  
  edge_df <- as.data.frame(as.table(sim_mat), stringsAsFactors = FALSE) %>%
    dplyr::rename(
      from = Var1,
      to = Var2,
      similarity = Freq
    ) %>%
    dplyr::filter(
      from != to,
      similarity >= sim_cutoff
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      pair = paste(sort(c(from, to)), collapse = "__")
    ) %>%
    dplyr::ungroup() %>%
    dplyr::distinct(pair, .keep_all = TRUE) %>%
    dplyr::select(-pair)
}

cat("GO-GO 连线数量：", nrow(edge_df), "\n")
cat("当前 similarity cutoff：", sim_cutoff, "\n")


# =========================
# 网络布局
# =========================

g <- igraph::graph_from_data_frame(
  edge_df,
  directed = FALSE,
  vertices = data.frame(name = go_ids)
)

if (igraph::gsize(g) == 0) {
  
  set.seed(123)
  layout_xy <- matrix(
    runif(length(go_ids) * 2),
    ncol = 2
  )
  rownames(layout_xy) <- go_ids
  
  cluster_vec <- rep(1, length(go_ids))
  names(cluster_vec) <- go_ids
  
} else {
  
  set.seed(123)
  layout_xy <- igraph::layout_with_fr(g)
  rownames(layout_xy) <- igraph::V(g)$name
  
  cl <- igraph::cluster_louvain(g)
  cluster_vec <- cl$membership
  names(cluster_vec) <- igraph::V(g)$name
}

layout_span_raw <- max(
  diff(range(layout_xy[, 1], na.rm = TRUE)),
  diff(range(layout_xy[, 2], na.rm = TRUE))
)

if (!is.finite(layout_span_raw) || layout_span_raw == 0) {
  layout_span_raw <- 1
}

layout_xy[, 1] <- (layout_xy[, 1] - mean(layout_xy[, 1], na.rm = TRUE)) * node_spacing_factor
layout_xy[, 2] <- (layout_xy[, 2] - mean(layout_xy[, 2], na.rm = TRUE)) * node_spacing_factor

term_info <- go_plot %>%
  dplyr::group_by(GO.ID) %>%
  dplyr::summarise(
    Term = dplyr::first(Term),
    .groups = "drop"
  )

layout_df <- data.frame(
  GO.ID = rownames(layout_xy),
  x = layout_xy[, 1],
  y = layout_xy[, 2],
  cluster = cluster_vec[rownames(layout_xy)],
  stringsAsFactors = FALSE
) %>%
  dplyr::left_join(term_info, by = "GO.ID") %>%
  dplyr::mutate(
    GO.ID = trimws(as.character(GO.ID)),
    cluster = as.factor(cluster)
  )


# =========================
# 连线坐标
# =========================

edge_plot <- edge_df %>%
  dplyr::left_join(
    layout_df %>%
      dplyr::select(from = GO.ID, x_from = x, y_from = y),
    by = "from"
  ) %>%
  dplyr::left_join(
    layout_df %>%
      dplyr::select(to = GO.ID, x_to = x, y_to = y),
    by = "to"
  ) %>%
  dplyr::filter(
    !is.na(x_from),
    !is.na(y_from),
    !is.na(x_to),
    !is.na(y_to)
  )

cat("可绘制连线数量：", nrow(edge_plot), "\n")


# =========================
# 多扇区饼图数据
# =========================

group_levels <- c(
  "Hstr_A2A", "Hstr_A2B", "Hstr_B2A", "Hstr_B2B",
  "Kcus_A2A", "Kcus_A2B", "Kcus_B2A", "Kcus_B2B"
)

ab_levels <- c("A2A", "A2B", "B2A", "B2B")

node_base <- go_plot %>%
  dplyr::mutate(
    Group = factor(Group, levels = group_levels),
    AB_class = factor(AB_class, levels = ab_levels),
    Species2 = factor(Species2, levels = c("Hstr", "Kcus"))
  ) %>%
  dplyr::group_by(GO.ID, Group, Species2, AB_class) %>%
  dplyr::summarise(
    logP = max(logP, na.rm = TRUE),
    Fisher.p = min(Fisher.p, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    layout_df %>%
      dplyr::select(GO.ID, x, y, cluster),
    by = "GO.ID"
  ) %>%
  dplyr::filter(
    !is.na(x),
    !is.na(y),
    is.finite(logP)
  )

fixed_r <- layout_span_raw * circle_radius_factor

pie_center <- node_base %>%
  dplyr::group_by(GO.ID) %>%
  dplyr::summarise(
    x = dplyr::first(x),
    y = dplyr::first(y),
    n_group = dplyr::n_distinct(Group),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    radius = fixed_r
  )

pie_df <- node_base %>%
  dplyr::left_join(
    pie_center %>%
      dplyr::select(GO.ID, radius, n_group),
    by = "GO.ID"
  ) %>%
  dplyr::group_by(GO.ID, Species2) %>%
  dplyr::arrange(AB_class, .by_group = TRUE) %>%
  dplyr::mutate(
    slice_id_species = dplyr::row_number(),
    n_species_group = dplyr::n(),
    start = dplyr::case_when(
      Species2 == "Hstr" ~ pi + pi * (slice_id_species - 1) / n_species_group,
      Species2 == "Kcus" ~ 0  + pi * (slice_id_species - 1) / n_species_group
    ),
    end = dplyr::case_when(
      Species2 == "Hstr" ~ pi + pi * slice_id_species / n_species_group,
      Species2 == "Kcus" ~ 0  + pi * slice_id_species / n_species_group
    )
  ) %>%
  dplyr::ungroup()

cat("有重复来源的 GO term 数：", sum(pie_center$n_group > 1), "\n")


# =========================
# 颜色刻度
# =========================

make_lim <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (!all(is.finite(r))) {
    r <- c(0, 1)
  }
  if (diff(r) == 0) {
    r <- r + c(-0.001, 0.001)
  }
  r
}

logP_lim_common <- make_lim(pie_df$logP)
logP_breaks_common <- pretty(logP_lim_common, n = 4)

cat("共同 logP 范围：", logP_lim_common[1], " - ", logP_lim_common[2], "\n")


# =========================
# 背景 cluster
# =========================

hull_df <- layout_df %>%
  dplyr::filter(
    !is.na(x),
    !is.na(y),
    !is.na(cluster)
  ) %>%
  dplyr::group_by(cluster) %>%
  dplyr::mutate(n_in_cluster = dplyr::n()) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n_in_cluster >= 3)


# =========================
# cluster 标签
# =========================

if (igraph::gsize(g) > 0) {
  degree_df <- data.frame(
    GO.ID = names(igraph::degree(g)),
    degree = as.numeric(igraph::degree(g)),
    stringsAsFactors = FALSE
  )
} else {
  degree_df <- data.frame(
    GO.ID = layout_df$GO.ID,
    degree = 0,
    stringsAsFactors = FALSE
  )
}

go_logp_info <- go_plot %>%
  dplyr::group_by(GO.ID) %>%
  dplyr::summarise(
    max_logP = max(logP, na.rm = TRUE),
    .groups = "drop"
  )

layout_df2 <- layout_df %>%
  dplyr::left_join(degree_df, by = "GO.ID") %>%
  dplyr::left_join(go_logp_info, by = "GO.ID")

cluster_label_df <- layout_df2 %>%
  dplyr::filter(!is.na(cluster), !is.na(Term)) %>%
  dplyr::group_by(cluster) %>%
  dplyr::mutate(
    n_in_cluster = dplyr::n(),
    cluster_x = mean(x, na.rm = TRUE),
    cluster_y = mean(y, na.rm = TRUE)
  ) %>%
  dplyr::filter(n_in_cluster >= 3) %>%
  dplyr::arrange(
    dplyr::desc(degree),
    dplyr::desc(max_logP),
    .by_group = TRUE
  ) %>%
  dplyr::slice_head(n = 1) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    cluster_label = stringr::str_wrap(Term, width = 28)
  )


# =========================
# GO.ID 标签
# =========================

label_df <- pie_center %>%
  dplyr::left_join(
    layout_df %>%
      dplyr::select(GO.ID, Term),
    by = "GO.ID"
  ) %>%
  dplyr::select(GO.ID, Term, x, y, radius) %>%
  dplyr::distinct() %>%
  dplyr::mutate(
    label_x = x,
    label_y = y + radius * label_offset_factor,
    GO_label = GO.ID
  )


# =========================
# 画图
# =========================

p <- ggplot() +
  
  ggforce::geom_mark_hull(
    data = hull_df,
    aes(
      x = x,
      y = y,
      group = cluster
    ),
    concavity = 5,
    expand = unit(5, "mm"),
    alpha = 0.16,
    fill = "grey88",
    color = NA,
    show.legend = FALSE
  ) +
  
  geom_segment(
    data = edge_plot,
    aes(
      x = x_from,
      y = y_from,
      xend = x_to,
      yend = y_to,
      linewidth = similarity,
      alpha = similarity
    ),
    color = "grey45",
    lineend = "round",
    show.legend = TRUE
  ) +
  
  scale_linewidth_continuous(
    range = c(0.5, 2.6),
    name = "GO semantic\nsimilarity"
  ) +
  
  scale_alpha_continuous(
    range = c(0.25, 0.75),
    name = "GO semantic\nsimilarity"
  ) +
  
  guides(
    alpha = "none"
  )

if (show_cluster_label) {
  p <- p +
    geom_label(
      data = cluster_label_df,
      aes(
        x = cluster_x,
        y = cluster_y,
        label = cluster_label
      ),
      size = 3.2,
      fontface = "bold",
      color = "black",
      fill = "white",
      alpha = 0.82,
      label.size = 0.25,
      label.padding = unit(0.18, "lines"),
      show.legend = FALSE
    )
}

p <- p +
  ggforce::geom_arc_bar(
    data = pie_center,
    aes(
      x0 = x,
      y0 = y,
      r0 = 0,
      r = radius,
      start = 0,
      end = 2 * pi
    ),
    fill = "white",
    color = "grey65",
    linewidth = 0.35,
    alpha = 1,
    show.legend = FALSE
  )

p <- p +
  ggforce::geom_arc_bar(
    data = pie_df %>% dplyr::filter(Species2 == "Hstr"),
    aes(
      x0 = x,
      y0 = y,
      r0 = 0,
      r = radius,
      start = start,
      end = end,
      fill = logP,
      color = AB_class
    ),
    linewidth = 1.05,
    alpha = 0.96
  ) +
  scale_fill_gradient(
    low = hstr_low_color,
    high = hstr_high_color,
    limits = logP_lim_common,
    breaks = logP_breaks_common,
    name = "Hstr\n-log10(Fisher.p)"
  ) +
  ggnewscale::new_scale_fill()

p <- p +
  ggforce::geom_arc_bar(
    data = pie_df %>% dplyr::filter(Species2 == "Kcus"),
    aes(
      x0 = x,
      y0 = y,
      r0 = 0,
      r = radius,
      start = start,
      end = end,
      fill = logP,
      color = AB_class
    ),
    linewidth = 1.05,
    alpha = 0.96
  ) +
  scale_fill_gradient(
    low = kcus_low_color,
    high = kcus_high_color,
    limits = logP_lim_common,
    breaks = logP_breaks_common,
    name = "Kcus\n-log10(Fisher.p)"
  ) +
  scale_color_manual(
    values = c(
      "A2A" = "black",
      "A2B" = "#E69F00",
      "B2A" = "#009E73",
      "B2B" = "#CC79A7"
    ),
    name = "AB class"
  ) +
  coord_equal(clip = "off") +
  theme_void(base_size = 12) +
  theme(
    legend.position = "right",
    plot.margin = margin(35, 35, 35, 35),
    plot.title = element_blank()
  )

if (show_GO_label) {
  p <- p +
    geom_text(
      data = label_df,
      aes(
        x = label_x,
        y = label_y,
        label = GO_label
      ),
      size = 2.3,
      color = "black",
      lineheight = 0.85,
      check_overlap = FALSE,
      show.legend = FALSE
    )
}

print(p)


# =========================
# 保存结果
# =========================

ggsave(
  filename = file.path(outdir, "GO_cluster_Hstr_left_Kcus_right_GOID_only.pdf"),
  plot = p,
  width = 12,
  height = 10,
  units = "in"
)

write.csv(
  go_top10_seed,
  file = file.path(outdir, "GO_top10_seed_by_table_order.csv"),
  row.names = FALSE
)

write.csv(
  go_plot,
  file = file.path(outdir, "GO_plot_records_recovered_from_all_tables.csv"),
  row.names = FALSE
)

write.csv(
  pie_df,
  file = file.path(outdir, "GO_pie_plot_data_Hstr_left_Kcus_right.csv"),
  row.names = FALSE
)

write.csv(
  label_df,
  file = file.path(outdir, "GO_label_df_GOID_only_check.csv"),
  row.names = FALSE
)

write.csv(
  cluster_label_df,
  file = file.path(outdir, "GO_cluster_big_title_check.csv"),
  row.names = FALSE
)


# =========================
# 导出网络节点和边
# =========================

go_main_ab_export <- go_plot %>%
  dplyr::group_by(GO.ID, AB_class) %>%
  dplyr::summarise(
    max_logP_AB = max(logP, na.rm = TRUE),
    n_record_AB = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::group_by(GO.ID) %>%
  dplyr::arrange(
    dplyr::desc(max_logP_AB),
    dplyr::desc(n_record_AB),
    AB_class,
    .by_group = TRUE
  ) %>%
  dplyr::slice_head(n = 1) %>%
  dplyr::ungroup() %>%
  dplyr::rename(Main_AB_class = AB_class)

go_logp_info_export <- go_plot %>%
  dplyr::group_by(GO.ID) %>%
  dplyr::summarise(
    max_logP = max(logP, na.rm = TRUE),
    .groups = "drop"
  )

if (igraph::gsize(g) > 0) {
  
  degree_export <- data.frame(
    GO.ID = names(igraph::degree(g)),
    Degree = as.numeric(igraph::degree(g)),
    Weighted_degree = as.numeric(
      igraph::strength(g, weights = igraph::E(g)$similarity)
    ),
    stringsAsFactors = FALSE
  )
  
} else {
  
  degree_export <- data.frame(
    GO.ID = layout_df$GO.ID,
    Degree = 0,
    Weighted_degree = 0,
    stringsAsFactors = FALSE
  )
}

node_export <- layout_df %>%
  dplyr::left_join(
    degree_export,
    by = "GO.ID"
  ) %>%
  dplyr::left_join(
    go_logp_info_export,
    by = "GO.ID"
  ) %>%
  dplyr::left_join(
    go_main_ab_export %>%
      dplyr::select(GO.ID, Main_AB_class, max_logP_AB, n_record_AB),
    by = "GO.ID"
  ) %>%
  dplyr::left_join(
    pie_center %>%
      dplyr::select(GO.ID, radius, n_group),
    by = "GO.ID"
  ) %>%
  dplyr::mutate(
    label = GO.ID
  ) %>%
  dplyr::select(
    GO.ID,
    label,
    Term,
    cluster,
    Main_AB_class,
    x,
    y,
    radius,
    n_group,
    Degree,
    Weighted_degree,
    max_logP,
    max_logP_AB,
    n_record_AB
  )

write.csv(
  node_export,
  file = file.path(outdir, "GO_network_nodes.csv"),
  row.names = FALSE
)

write.table(
  node_export,
  file = file.path(outdir, "GO_network_nodes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

edge_export <- edge_plot %>%
  dplyr::select(
    from,
    to,
    similarity,
    x_from,
    y_from,
    x_to,
    y_to
  ) %>%
  dplyr::arrange(dplyr::desc(similarity))

write.csv(
  edge_export,
  file = file.path(outdir, "GO_network_edges.csv"),
  row.names = FALSE
)

write.table(
  edge_export,
  file = file.path(outdir, "GO_network_edges.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cytoscape_nodes <- node_export %>%
  dplyr::rename(
    id = GO.ID,
    name = label
  )

write.table(
  cytoscape_nodes,
  file = file.path(outdir, "GO_network_nodes_for_Cytoscape.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cytoscape_edges <- edge_export %>%
  dplyr::rename(
    source = from,
    target = to,
    weight = similarity
  )

write.table(
  cytoscape_edges,
  file = file.path(outdir, "GO_network_edges_for_Cytoscape.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)