library(rtracklayer)
library(GenomicRanges)
library(ggplot2)
library(ggpubr)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)


gff_file_sp1 <- args[1]
gff_file_sp2 <- args[2]
te_file_sp1  <- args[3]
te_file_sp2  <- args[4]
expr_file_sp1 <- args[5]
expr_file_sp2 <- args[6]

sp1_name <- args[7]
sp2_name <- args[8]

out_prefix <- ifelse(length(args) >= 9, args[9], "LTR_gene_expression")
expr_col_arg <- ifelse(length(args) >= 10, args[10], "auto")


read_expression_file <- function(expr_file, species_name, expr_col = "auto") {
  
  df <- read.table(
    expr_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = ""
  )
  
  gene_candidates <- c("GeneID", "gene_id", "Gene", "gene", "ID", "id")
  gene_col <- gene_candidates[gene_candidates %in% colnames(df)][1]
  
  if (is.na(gene_col)) {
    stop("Cannot find GeneID column in expression file: ", expr_file)
  }
  
  if (expr_col != "auto") {
    
    if (!expr_col %in% colnames(df)) {
      stop("Expression column not found: ", expr_col)
    }
    
    df2 <- df %>%
      transmute(
        GeneID = as.character(.data[[gene_col]]),
        Expression = as.numeric(.data[[expr_col]])
      )
    
    expr_label <- expr_col
    
  } else {
    
    expr_candidates <- c(
      "TPM", "tpm",
      "FPKM", "fpkm",
      "Expression", "expression",
      "expr", "Expr",
      "mean_TPM", "Mean_TPM",
      "value", "Value"
    )
    
    expr_col2 <- expr_candidates[expr_candidates %in% colnames(df)][1]
    
    if (!is.na(expr_col2)) {
      
      df2 <- df %>%
        transmute(
          GeneID = as.character(.data[[gene_col]]),
          Expression = as.numeric(.data[[expr_col2]])
        )
      
      expr_label <- expr_col2
      
    } else {
      
      numeric_cols <- colnames(df)[sapply(df, is.numeric)]
      numeric_cols <- setdiff(numeric_cols, gene_col)
      
      if (length(numeric_cols) == 0) {
        stop("Cannot find expression column in: ", expr_file)
      }
      
      df2 <- df %>%
        mutate(
          Expression = rowMeans(
            dplyr::select(., all_of(numeric_cols)),
            na.rm = TRUE
          )
        ) %>%
        transmute(
          GeneID = as.character(.data[[gene_col]]),
          Expression = as.numeric(Expression)
        )
      
      expr_label <- "mean_expression"
    }
  }
  
  df2 <- df2 %>%
    filter(
      !is.na(GeneID),
      GeneID != "",
      !is.na(Expression),
      is.finite(Expression)
    ) %>%
    group_by(GeneID) %>%
    summarise(
      Expression = mean(Expression, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Species = species_name,
      ExprLabel = expr_label
    )
  
  return(df2)
}


get_ltr_gene_group <- function(gff_path, te_path, species_name) {
  
  gr_gff <- rtracklayer::import(gff_path)
  genes_gr <- gr_gff[gr_gff$type == "gene"]
  
  if (length(genes_gr) == 0) {
    stop("No gene features found in: ", gff_path)
  }
  
  if (!"ID" %in% colnames(mcols(genes_gr))) {
    stop("No ID attribute found in gene features: ", gff_path)
  }
  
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
  
  df <- data.frame(
    GeneID = as.character(mcols(genes_gr)$ID),
    Group = gene_groups,
    Species = species_name,
    stringsAsFactors = FALSE
  )
  
  return(df)
}


group_sp1 <- get_ltr_gene_group(
  gff_file_sp1,
  te_file_sp1,
  sp1_name
)

group_sp2 <- get_ltr_gene_group(
  gff_file_sp2,
  te_file_sp2,
  sp2_name
)

expr_sp1 <- read_expression_file(
  expr_file_sp1,
  sp1_name,
  expr_col_arg
)

expr_sp2 <- read_expression_file(
  expr_file_sp2,
  sp2_name,
  expr_col_arg
)

plot_data <- rbind(
  left_join(expr_sp1, group_sp1, by = c("GeneID", "Species")),
  left_join(expr_sp2, group_sp2, by = c("GeneID", "Species"))
)

plot_data <- plot_data %>%
  filter(
    !is.na(Group),
    !is.na(Expression),
    is.finite(Expression),
    Expression >= 0
  ) %>%
  mutate(
    log2Expression = log2(Expression + 1)
  )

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
  file = paste0(out_prefix, ".gene_expression_data.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

expr_label <- unique(plot_data$ExprLabel)[1]

p <- ggplot(
  plot_data,
  aes(
    x = Species,
    y = log2Expression,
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
    y = paste0("Gene expression log2(", expr_label, " + 1)")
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
  paste0(out_prefix, ".gene_expression.pdf"),
  plot = p,
  width = 6,
  height = 6
)