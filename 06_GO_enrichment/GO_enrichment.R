suppressPackageStartupMessages({
  library(topGO)
  library(dplyr)
  library(data.table)
})


args <- commandArgs(trailingOnly = TRUE)
gene2go_file <- args[1]
target_gene_file <- args[2]
out_prefix <- args[3]

ontology <- ifelse(length(args) >= 4, args[4], "BP")
p_cutoff <- ifelse(length(args) >= 5, as.numeric(args[5]), 0.01)

# =========================
# 读取 gene-GO 注释文件
# =========================

gene2go_df <- fread(
  gene2go_file,
  header = FALSE,
  sep = "\t",
  data.table = FALSE,
  fill = TRUE,
  quote = ""
)

if (ncol(gene2go_df) < 2) {
  stop("gene2go file must contain at least two columns: GeneID and GO_ID")
}

gene2go_df <- gene2go_df[, 1:2]
colnames(gene2go_df) <- c("gene_id", "go_id")

gene2go_df <- gene2go_df %>%
  mutate(
    gene_id = as.character(gene_id),
    go_id = as.character(go_id)
  ) %>%
  filter(
    !is.na(gene_id),
    gene_id != "",
    !is.na(go_id),
    go_id != ""
  )

# 如果一行里有多个 GO，用逗号、分号或空格分隔，也可以自动拆开
gene2go_df <- gene2go_df %>%
  tidyr::separate_rows(go_id, sep = "[,; ]+") %>%
  filter(grepl("^GO:", go_id)) %>%
  distinct()

geneID2GO <- split(
  gene2go_df$go_id,
  gene2go_df$gene_id
)

geneID2GO <- lapply(geneID2GO, unique)

all_gene_ids <- names(geneID2GO)

# =========================
# 读取目标基因列表
# =========================

target_gene <- fread(
  target_gene_file,
  header = FALSE,
  data.table = FALSE
)

target_gene <- unique(as.character(target_gene[[1]]))
target_gene <- target_gene[!is.na(target_gene) & target_gene != ""]

geneList <- factor(as.integer(all_gene_ids %in% target_gene))
names(geneList) <- all_gene_ids

cat("Total genes with GO annotation:", length(all_gene_ids), "\n")
cat("Target genes:", length(target_gene), "\n")
cat("Target genes with GO annotation:", sum(geneList == 1), "\n")

# =========================
# topGO 富集分析
# =========================

GOdata <- new(
  "topGOdata",
  ontology = ontology,
  allGenes = geneList,
  annot = annFUN.gene2GO,
  gene2GO = geneID2GO
)

fisher_result <- runTest(
  GOdata,
  algorithm = "classic",
  statistic = "fisher"
)

all_go_terms <- usedGO(GOdata)

gene_table <- GenTable(
  GOdata,
  Fisher.p = fisher_result,
  topNodes = length(all_go_terms),
  numChar = 5000000
)

# =========================
# BH / FDR 校正
# =========================

pval_vec <- score(fisher_result)

pval_df <- data.frame(
  GO.ID = names(pval_vec),
  raw_p = as.numeric(pval_vec),
  stringsAsFactors = FALSE
) %>%
  mutate(
    adjust.p = p.adjust(raw_p, method = "BH")
  )

gene_table <- gene_table %>%
  left_join(
    pval_df %>% select(GO.ID, adjust.p),
    by = "GO.ID"
  ) %>%
  mutate(
    Fisher.p.numeric = as.numeric(pval_df$raw_p[match(GO.ID, pval_df$GO.ID)])
  ) %>%
  arrange(Fisher.p.numeric)

# =========================
# 输出结果
# =========================

write.table(
  gene_table,
  file = paste0(out_prefix, "_topGO_all_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

gene_table_sig <- gene_table %>%
  filter(Fisher.p.numeric < p_cutoff)

write.table(
  gene_table_sig,
  file = paste0(out_prefix, "_topGO_p", p_cutoff, "_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

gene_table_fdr_sig <- gene_table %>%
  filter(adjust.p < 0.05)

write.table(
  gene_table_fdr_sig,
  file = paste0(out_prefix, "_topGO_FDR0.05_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)