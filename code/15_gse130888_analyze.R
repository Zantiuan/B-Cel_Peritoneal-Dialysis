# GSE130888 单细胞分析：聚类、注释、长期 vs 短期差异丰度、B 细胞签名归因
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(magrittr)
})
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
set.seed(42)

qc <- readRDS(file.path(root, "data/proc/gse130888_qc.rds"))
cat("=== Cells:", ncol(qc), "===\n")

# ---------- 1) 标准化与聚类 ----------
obj <- qc %>%
  NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA(npcs = 30)
obj <- FindNeighbors(obj, dims = 1:20) %>% FindClusters(resolution = 0.6)
obj <- RunUMAP(obj, dims = 1:20, seed.use = 42)
cat("clusters:", length(unique(obj$seurat_clusters)), "\n")
print(table(obj$seurat_clusters, obj$group))

# ---------- 2) 细胞类型注释（marker 平均表达打分） ----------
cat("\n=== Cell type annotation ===\n")
markers <- list(
  B_cells     = c("CD79A","MS4A1","CD24","BLK","CCR7","CXCR5","CD40LG","IGHM","IGHG1"),
  T_cells     = c("CD3D","CD3E","CD8A","CD8B","TRAC"),
  Myeloid     = c("CD68","MRC1","CD14","FCGR3A","LYZ","C1QA"),
  Mesothelial = c("MSLN","UPK3B","UPK1A","KRT19","AQP1","CA9"),
  Plasma      = c("MZB1","JCHAIN","SDC1","XBP1"),
  Endothelial = c("PECAM1","VWF","EMCN","CLDN5")
)
all_markers <- unique(unlist(markers))
avail <- intersect(all_markers, rownames(obj))
cat("markers available:", paste(avail, collapse = ","), "\n")

# 稳健模块打分：对每个模块基因在细胞间做 z-score（scale 作用于列，故先转置），
# 每细胞取模块基因 z-score 均值；避免高表达髓系基因（LYZ/CD68）主导
fd <- GetAssayData(obj, assay = "RNA", layer = "data")
score_cols <- names(markers)
mod_scores <- matrix(0, nrow = ncol(obj), ncol = length(markers),
                     dimnames = list(colnames(obj), score_cols))
for (nm in names(markers)) {
  g <- intersect(markers[[nm]], rownames(fd))
  if (length(g) == 0) {
    warning("no available markers for ", nm, "; skipped")
    next
  }
  ex <- as.matrix(fd[g, , drop = FALSE])        # 基因(行) x 细胞(列)
  z <- t(scale(t(ex)))                          # 每个基因在细胞间 z-score
  z[is.na(z)] <- 0                               # 全零基因 -> NaN -> 0
  mod_scores[, nm] <- colMeans(z)               # 每细胞：模块基因 z-score 均值
}
cat("module scores computed\n")

# 每细胞取最高分模块 -> 细胞类型；每簇取多数类型 -> 簇注释
cell_ct <- score_cols[apply(mod_scores, 1, which.max)]
obj$cell_type_cell <- cell_ct
cl_vec <- as.character(obj$seurat_clusters)
tab_cl <- table(cell_type = cell_ct, cluster = cl_vec)   # 行=细胞类型, 列=簇
ct_per_cluster <- rownames(tab_cl)[apply(as.matrix(tab_cl), 2, which.max)]
names(ct_per_cluster) <- colnames(tab_cl)
cat("cluster -> cell type:\n"); print(ct_per_cluster)

obj$cell_type <- unname(ct_per_cluster[cl_vec])
print(table(obj$cell_type, obj$group))

# 打分表（每簇各模块均值，供图表与核验）
sc_ann <- aggregate(mod_scores, by = list(cluster = cl_vec), FUN = mean)
fwrite(sc_ann, file.path(root, "results/gse130888_cluster_scores.tsv"), sep = "\t")

# ---------- 3) 组间细胞类型丰度 ----------
cat("\n=== Cell type fractions by group ===\n")
ct_tab <- as.data.table(obj@meta.data)[, .N, by = .(group, cell_type)]
ct_tab[, frac := N / sum(N), by = group]
ct_pivot <- dcast(ct_tab, group ~ cell_type, value.var = "frac", fill = 0)
cat("cell-type fractions per group:\n"); print(ct_pivot, row.names = FALSE)
fwrite(ct_pivot, file.path(root, "results/gse130888_celltype_fractions.tsv"), sep = "\t")

# 每样本 B 细胞比例
cat("\n=== B-cell fraction per sample ===\n")
b_all <- obj$cell_type == "B_cells"
b_by_gsm <- tapply(b_all, obj$gsm, mean)
b_df <- data.table(gsm = names(b_by_gsm),
                   group = as.character(obj$group[match(names(b_by_gsm), obj$gsm)]),
                   b_frac = as.numeric(b_by_gsm))
b_df <- b_df[order(group, gsm)]
cat("per-sample B-cell fraction:\n"); print(b_df)
fwrite(b_df, file.path(root, "results/gse130888_bcell_fraction_per_sample.tsv"), sep = "\t")

b_summary <- b_df[, .(mean_frac = mean(b_frac), sd_frac = sd(b_frac), n_samples = .N), by = group]
b_summary[, group := factor(group, levels = c("HC","Short","Long"))]
b_summary <- b_summary[order(group)]
cat("B-cell fraction summary:\n"); print(b_summary)
fwrite(b_summary, file.path(root, "results/gse130888_bcell_fraction_summary.tsv"), sep = "\t")

# 组间检验（样本为独立单元）：B 细胞比例 HC vs Short vs Long
b_by_group <- split(b_df$b_frac, b_df$group)
kw <- kruskal.test(b_df$b_frac, b_df$group)
cat(sprintf("Kruskal-Wallis B-cell fraction: H = %.3f, p = %.4f\n", kw$statistic, kw$p.value))
if (all(c("Long","Short") %in% names(b_by_group))) {
  wt <- wilcox.test(b_by_group$Long, b_by_group$Short)
  cat(sprintf("Long vs Short Wilcoxon: W = %.1f, p = %.4f\n", wt$statistic, wt$p.value))
}
if (all(c("Long","HC") %in% names(b_by_group))) {
  wt2 <- wilcox.test(b_by_group$Long, b_by_group$HC)
  cat(sprintf("Long vs HC Wilcoxon: W = %.1f, p = %.4f\n", wt2$statistic, wt2$p.value))
}

# ---------- 4) hub 基因在 B 细胞簇的表达 ----------
cat("\n=== Hub gene expression in B-cell cluster ===\n")
hubs <- intersect(c("CD79A","MS4A1","CD24","BLK","CCR7","CXCR5","CD40LG"), rownames(obj))
b_cells <- colnames(obj)[obj$cell_type == "B_cells"]
cat("B-cell cluster size:", length(b_cells), "cells\n")
fd_hub <- FetchData(obj, vars = hubs, cells = b_cells)
hub_mat <- as.matrix(fd_hub[, hubs, drop = FALSE])   # 细胞(行) x 基因(列)
hub_avg <- colMeans(hub_mat, na.rm = TRUE)           # 跨细胞对每个基因取均值
hub_df <- data.frame(gene = colnames(hub_mat),
                     avg_expr_Bcells = as.numeric(hub_avg),
                     stringsAsFactors = FALSE)
hub_df <- hub_df[order(-hub_df$avg_expr_Bcells), ]
print(hub_df)
fwrite(hub_df, file.path(root, "results/gse130888_hub_genes_Bcells.tsv"), sep = "\t")

# CD24 各细胞类型表达（检查间皮 vs B 细胞表达矛盾）
cat("\n=== CD24 expression by cell type ===\n")
cd24_avg <- AverageExpression(obj, features = "CD24", group.by = "cell_type")$RNA
cd24_df <- data.frame(cell_type = colnames(cd24_avg), cd24_avg = as.numeric(cd24_avg))
cd24_df <- cd24_df[order(-cd24_df$cd24_avg), ]
print(cd24_df)
fwrite(cd24_df, file.path(root, "results/gse130888_cd24_by_celltype.tsv"), sep = "\t")

# ---------- 5) 保存 ----------
saveRDS(obj, file.path(root, "data/proc/gse130888_analyzed.rds"))
cat("\nSaved: data/proc/gse130888_analyzed.rds\n")
