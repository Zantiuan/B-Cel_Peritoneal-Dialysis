# 23_sc_standard_qc.R — 单细胞标准动作：doublet 去除 + ambient RNA 校正 + Harmony 批次整合
# + resolution 敏感性 + marker dot plot + 主结论稳健性核对
# 起点：data/proc/gse130888_qc_current.rds（7,950 细胞，现有分析所用对象）
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(magrittr)
  library(ggplot2)
})
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
set.seed(42)

# ---------- 0) 加载当前 QC 对象 ----------
cat("=== 0) Load current QC object ===\n")
obj <- readRDS(file.path(root, "data/proc/gse130888_qc_current.rds"))
cat("start cells:", ncol(obj), " genes:", nrow(obj), "\n")
cat("cells per sample:\n"); print(table(obj$gsm))

# ---------- 1) scDblFinder doublet 去除 ----------
cat("\n=== 1) scDblFinder doublet detection ===\n")
suppressPackageStartupMessages(library(scDblFinder))
sce <- as.SingleCellExperiment(obj)
sce_out <- scDblFinder(sce, dbr = 0.06)
db_cl <- colData(sce_out)$scDblFinder.class   # factor: singlet / doublet
cat("doublet rate overall:", mean(db_cl == "doublet"), "\n")
db_df <- data.table(gsm = colnames(obj),
                    group = as.character(obj$group[match(colnames(obj), obj$gsm)]),
                    doublet = as.character(db_cl))
db_summary <- db_df[, .(n_cells = .N,
                        n_doublet = sum(doublet == "doublet"),
                        dbr = mean(doublet == "doublet")), by = .(gsm, group)]
db_summary <- db_summary[order(group, -dbr)]
print(db_summary)
fwrite(db_summary, file.path(root, "results/gse130888_doublet_summary.tsv"), sep = "\t")

keep <- colnames(obj)[db_cl == "singlet"]
obj_s <- subset(obj, cells = keep)
cat("after doublet removal:", ncol(obj_s), "cells\n")
print(table(obj_s$gsm))
saveRDS(obj_s, file.path(root, "data/proc/gse130888_nodbl.rds"))

# ---------- 2) 标准化 + SoupX ambient RNA 校正 ----------
cat("\n=== 2) Normalize + SoupX ambient RNA correction ===\n")
suppressPackageStartupMessages(library(SoupX))
obj_s <- NormalizeData(obj_s, normalization.method = "LogNormalize", scale.factor = 10000)
obj_s <- FindVariableFeatures(obj_s, selection.method = "vst", nfeatures = 3000)
obj_s <- ScaleData(obj_s)
obj_s <- RunPCA(obj_s, npcs = 30)
obj_s <- FindNeighbors(obj_s, dims = 1:20)
obj_s <- FindClusters(obj_s, resolution = 0.6)
cat("clusters before soup correction:", length(unique(obj_s$seurat_clusters)), "\n")

cl0 <- as.character(obj_s$seurat_clusters)

# ---- SoupX 1.6.2 需用 SoupChannel 工作流（Seurat 对象直接调会报
#      "sc must be a SoupChannel object"）。流程：构造 SoupChannel ->
#      setClusters -> estimateSoup -> autoEstCont(估 rho) -> adjustCounts ->
#      把校正后 counts 写回 Seurat。tod/toc 均用原始 counts（稀疏矩阵，避免
#      32 位 R 内存溢出）----
raw_counts <- GetAssayData(obj_s, assay = "RNA", layer = "counts")
soupx <- SoupChannel(tod = raw_counts, toc = raw_counts,
                     metaData = obj_s@meta.data, calcSoupProfile = FALSE)
cat("SoupChannel created. cells:", ncol(soupx$toc), "\n")

names(cl0) <- colnames(obj_s)   # 按细胞条码命名，供 setClusters 按行名匹配
soupx <- setClusters(soupx, cl0)
cat("setClusters OK\n")

soupx <- estimateSoup(soupx, soupRange = c(0, 1000))
cat("estimateSoup OK\n")

soupx <- autoEstCont(soupx, doPlot = FALSE, verbose = TRUE)
cat("autoEstCont OK. global rho:", format(soupx$metaData$rho[1], digits = 4), "\n")

adj_counts <- adjustCounts(soupx, method = "subtraction")
cat("adjustCounts OK. adjusted counts dim:", dim(adj_counts), "\n")

# 写回 Seurat 的 RNA counts（本对象由旧版格式加载，[[<- 校验会报错，
# 须用 SetAssayData）
obj_s <- SetAssayData(obj_s, assay = "RNA", layer = "counts", new.data = adj_counts)
cat("adjusted counts written back to Seurat\n")

# 污染比例表（按簇汇总 rho）
soup_df <- data.table(cluster = as.character(soupx$metaData$clusters),
                      rho = as.numeric(soupx$metaData$rho))
soup_df <- soup_df[, .(mean_rho = mean(rho), max_rho = max(rho)), by = cluster]
fwrite(soup_df, file.path(root, "results/gse130888_soup_contamination.tsv"), sep = "\t")
cat("mean contamination fraction (rho) per cluster:\n"); print(soup_df)

# 校正后重新标准化
obj_s <- NormalizeData(obj_s, normalization.method = "LogNormalize", scale.factor = 10000)
cat("after soup correction + re-normalize:", ncol(obj_s), "cells\n")

# ---------- 3) Harmony 批次整合（批次 = GSM 样本） ----------
cat("\n=== 3) Harmony batch integration (batch = GSM sample) ===\n")
suppressPackageStartupMessages(library(harmony))
obj_s <- ScaleData(obj_s)
obj_s <- RunPCA(obj_s, npcs = 30)
obj_s <- RunHarmony(obj_s, group.by = "gsm")
cat("harmony reduction dims:", ncol(Embeddings(obj_s, "harmony")), "\n")
obj_s <- FindNeighbors(obj_s, reduction = "harmony", dims = 1:20)
obj_s <- FindClusters(obj_s, resolution = 0.6, reduction = "harmony")
cat("clusters after harmony integration (res 0.6):", length(unique(obj_s$seurat_clusters)), "\n")
obj_s <- RunUMAP(obj_s, reduction = "harmony", dims = 1:20, seed.use = 42)

# ---------- 4) 细胞类型注释（marker 模块打分，与 15 号脚本一致） ----------
cat("\n=== 4) Cell-type annotation ===\n")
markers <- list(
  B_cells     = c("CD79A","MS4A1","CD24","BLK","CCR7","CXCR5","CD40LG","IGHM","IGHG1"),
  T_cells     = c("CD3D","CD3E","CD8A","CD8B","TRAC"),
  Myeloid     = c("CD68","MRC1","CD14","FCGR3A","LYZ","C1QA"),
  Mesothelial = c("MSLN","UPK3B","UPK1A","KRT19","AQP1","CA9"),
  Plasma      = c("MZB1","JCHAIN","SDC1","XBP1"),
  Endothelial = c("PECAM1","VWF","EMCN","CLDN5")
)
fd <- GetAssayData(obj_s, assay = "RNA", layer = "data")
score_cols <- names(markers)
mod_scores <- matrix(0, nrow = ncol(obj_s), ncol = length(markers),
                     dimnames = list(colnames(obj_s), score_cols))
for (nm in names(markers)) {
  g <- intersect(markers[[nm]], rownames(fd))
  if (length(g) == 0) { warning("no available markers for ", nm, "; skipped"); next }
  ex <- as.matrix(fd[g, , drop = FALSE])
  z <- t(scale(t(ex)))
  z[is.na(z)] <- 0
  mod_scores[, nm] <- colMeans(z)
}
cell_ct <- score_cols[apply(mod_scores, 1, which.max)]
obj_s$cell_type_cell <- cell_ct
cl_vec <- as.character(obj_s$seurat_clusters)
tab_cl <- table(cell_type = cell_ct, cluster = cl_vec)
ct_per_cluster <- rownames(tab_cl)[apply(as.matrix(tab_cl), 2, which.max)]
names(ct_per_cluster) <- colnames(tab_cl)
cat("cluster -> cell type:\n"); print(ct_per_cluster)
obj_s$cell_type <- unname(ct_per_cluster[cl_vec])
print(table(obj_s$cell_type, obj_s$group))

# ---------- 5) resolution 敏感性 ----------
cat("\n=== 5) Resolution sensitivity ===\n")
res_list <- c(0.2, 0.4, 0.6, 0.8, 1.0)
sens_rows <- list()
for (r in res_list) {
  obj_r <- FindNeighbors(obj_s, reduction = "harmony", dims = 1:20)
  obj_r <- FindClusters(obj_r, resolution = r, reduction = "harmony")
  cl <- as.character(obj_r$seurat_clusters)
  tab <- table(cell_type = cell_ct, cluster = cl)
  ct_per_cl <- rownames(tab)[apply(as.matrix(tab), 2, which.max)]
  names(ct_per_cl) <- colnames(tab)
  ct_cl <- unname(ct_per_cl[cl])
  df <- data.table(resolution = r, group = obj_s$group, cell_type = ct_cl)
  # 正确计算：每个 (resolution, group) 内各细胞类型的占比
  fr <- df[, .(n_ct = .N), by = .(resolution, group, cell_type)]
  fr[, frac := n_ct / sum(n_ct), by = .(resolution, group)]
  sens_rows[[as.character(r)]] <- fr[, .(resolution, group, cell_type, frac)]
  cat(sprintf("res %.1f: %d clusters\n", r, length(unique(cl))))
}
sens_all <- rbindlist(sens_rows)
fwrite(sens_all, file.path(root, "results/gse130888_resolution_sensitivity.tsv"), sep = "\t")

# B 细胞比例随 resolution 的稳定性（每组均值）
b_sens <- sens_all[cell_type %in% c("B_cells","Plasma"),
                   .(mean_frac = mean(frac)), by = .(resolution, group, cell_type)]
fwrite(b_sens, file.path(root, "results/gse130888_resolution_bcell_sensitivity.tsv"), sep = "\t")
cat("B/plasma fraction by resolution x group:\n"); print(b_sens)

# ---------- 6) 主结论稳健性：doublet 去除前后 B 细胞比例 ----------
cat("\n=== 6) Robustness: B-cell fraction before vs after standard QC ===\n")
b_after <- obj_s$cell_type %in% c("B_cells", "Plasma")
b_after_df <- data.table(gsm = obj_s$gsm,
                         group = as.character(obj$group[match(obj_s$gsm, obj$gsm)]),
                         b_frac_after = b_after) %>%
  .[, .(b_frac = mean(b_frac_after)), by = .(gsm, group)]

b_before_file <- file.path(root, "results/gse130888_bcell_fraction_per_sample.tsv")
b_before_df <- fread(b_before_file)
b_before_df[, c("gsm","group") := .(gsm, group)]
b_before_df[, b_frac_before := b_frac]

rob <- merge(b_before_df[, .(gsm, group, b_frac_before)],
             b_after_df[, .(gsm, b_frac_after = b_frac)], by = "gsm")
rob <- rob[order(group, gsm)]
print(rob)
fwrite(rob, file.path(root, "results/gse130888_bcell_robustness.tsv"), sep = "\t")

for (nm in c("before", "after")) {
  col <- if (nm == "before") "b_frac_before" else "b_frac_after"
  kw <- kruskal.test(rob[[col]], rob$group)
  cat(sprintf("%s: KW H = %.3f, p = %.4f\n", nm, kw$statistic, kw$p.value))
}

# ---------- 7) Marker dot plot ----------
cat("\n=== 7) Marker dot plot ===\n")
dot_genes <- c("CD79A","MS4A1","CD24","JCHAIN","MZB1","IGHM",
               "CD3D","CD8A","CD68","MRC1","LYZ",
               "MSLN","UPK3B","AQP1","KRT19",
               "PECAM1","VWF","CLDN5")
dot_genes <- intersect(dot_genes, rownames(obj_s))
dot <- DotPlot(obj_s, features = dot_genes, group.by = "cell_type") +
  RotatedAxis()
ggsave(file.path(root, "figures", "supp_sc_marker_dotplot.png"),
       plot = dot, width = 9, height = 7, dpi = 300, limitsize = FALSE)
cat("saved supp_sc_marker_dotplot.png\n")

# ---------- 8) 图：doublet 率、Harmony UMAP、resolution 敏感性 ----------
cat("\n=== 8) Figures ===\n")
dir_fig <- file.path(root, "figures")

# 8a) doublet rate by sample
png(file.path(dir_fig, "supp_sc_doublet_rate.png"), width = 1800, height = 900, res = 300)
db_plot <- db_summary[order(group, gsm)]
db_plot$group <- factor(db_plot$group, levels = c("HC","Short","Long"),
                        labels = c("Healthy control","Short-term PD","Long-term PD"))
gcol <- c("Healthy control" = "grey65", "Short-term PD" = "#3B6EA5", "Long-term PD" = "#D73E3E")
barplot(db_plot$dbr, names.arg = db_plot$gsm, col = gcol[db_plot$group], las = 2,
        ylim = c(0, max(db_plot$dbr, na.rm = TRUE) * 1.2),
        main = "Doublet rate per sample (scDblFinder)", cex.names = 0.65)
legend("topright", legend = levels(db_plot$group), col = unname(gcol), pch = 15, bty = "n", cex = 0.8)
dev.off()
cat("saved supp_sc_doublet_rate.png\n")

# 8b) Harmony UMAP by group + cluster
png(file.path(dir_fig, "supp_sc_harmony_umap.png"), width = 2400, height = 1600, res = 300)
emb <- as.matrix(Embeddings(obj_s, "umap"))
par(mfrow = c(1, 2), mar = c(3.5, 3.5, 2.5, 1))
g_vec <- factor(obj_s$group, levels = c("HC","Short","Long"),
                labels = c("Healthy control","Short-term PD","Long-term PD"))
plot(emb[,1], emb[,2], col = gcol[g_vec], pch = 19, cex = 0.6,
     xlab = "", ylab = "", xaxt = "n", yaxt = "n",
     main = "Harmony UMAP by sample group")
legend("topright", legend = levels(g_vec), col = unname(gcol), pch = 19, bty = "n", cex = 0.8)
cl_ids <- sort(unique(cl_vec))
cl_cols <- setNames(rainbow(length(cl_ids)), cl_ids)
plot(emb[,1], emb[,2], col = cl_cols[cl_vec], pch = 19, cex = 0.6,
     xlab = "", ylab = "", xaxt = "n", yaxt = "n",
     main = "Harmony UMAP by cluster")
dev.off()
cat("saved supp_sc_harmony_umap.png\n")

# 8c) resolution 敏感性：B/plasma 比例
png(file.path(dir_fig, "supp_sc_resolution_sensitivity.png"), width = 2200, height = 1400, res = 300)
par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1))
ct_to_plot <- c("B_cells", "Plasma")
ct_to_plot <- ct_to_plot[sapply(ct_to_plot, function(ct) sum(b_sens$cell_type == ct) > 0)]
for (ct in ct_to_plot) {
  sub <- b_sens[cell_type == ct]
  sub$group <- factor(sub$group, levels = c("HC","Short","Long"),
                      labels = c("Healthy control","Short-term PD","Long-term PD"))
  sub$resolution <- factor(sub$resolution, levels = res_list)
  bx <- as.numeric(sub$resolution); by_ <- sub$mean_frac
  plot(bx, by_, col = gcol[sub$group], pch = 19, cex = 0.9,
       xlim = c(0.5, 5.5), xaxt = "n",
       xlab = "", ylab = "mean fraction",
       main = paste0(ct, " fraction across resolutions"))
  axis(1, at = 1:5, labels = as.character(res_list))
  for (lev in levels(sub$group)) {
    idx <- which(sub$group == lev)
    m <- mean(by_[idx])
    lines(c(min(bx[idx]), max(bx[idx])), c(m, m), col = gcol[lev], lwd = 2.5)
  }
}
# 簇数随 resolution
ncl <- sapply(res_list, function(r) {
  obj_r <- FindNeighbors(obj_s, reduction = "harmony", dims = 1:20)
  obj_r <- FindClusters(obj_r, resolution = r, reduction = "harmony")
  length(unique(obj_r$seurat_clusters))
})
plot(as.numeric(factor(res_list, levels = res_list)), ncl, pch = 19, col = "#5AA469",
     xlim = c(0.5, 5.5), xaxt = "n", xlab = "", ylab = "number of clusters",
     main = "Cluster number across resolutions")
axis(1, at = 1:5, labels = as.character(res_list))
dev.off()
cat("saved supp_sc_resolution_sensitivity.png\n")

# ---------- 9) 保存最终对象 ----------
saveRDS(obj_s, file.path(root, "data/proc/gse130888_standard.rds"))
cat("\nSaved: data/proc/gse130888_standard.rds")
cat(sprintf("Final: %d cells, %d clusters (harmony, res 0.6)\n",
            ncol(obj_s), length(unique(obj_s$seurat_clusters))))
cat("STANDARD_QC_DONE\n")
