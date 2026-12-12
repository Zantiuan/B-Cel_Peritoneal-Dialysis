# 20_b_plasma_cd24.R — B/浆细胞亚群鉴别 + CD24 统计检验
# 基于当前 QC（nFeature 200-6000, mt<25%）7,950 细胞，重跑聚类注释，
# 检查"B 细胞"簇的浆细胞属性，并对 CD24 做每细胞表达比例 + Wilcoxon 检验。
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(magrittr)
})
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
raw <- file.path(root, "data/raw/gse130888")
set.seed(42)

cat("=== 1) 加载矩阵 + 当前 QC ===\n")
mtx <- readMM(file.path(raw, "GSE130888_matrix.mtx.gz"))
feat <- fread(file.path(raw, "GSE130888_features.tsv.gz"),
              header = FALSE, sep = "\t", data.table = FALSE)
bc <- readLines(gzfile(file.path(raw, "GSE130888_barcodes.tsv.gz")))
rownames(mtx) <- make.unique(as.character(feat$V2))
colnames(mtx) <- bc

gsm_list <- c("GSM3755687","GSM3755688","GSM3755689","GSM3755690","GSM3755691",
              "GSM3755692","GSM3755693","GSM3755694","GSM3755695","GSM3755696",
              "GSM3755697","GSM3755698","GSM3755699")
gsm_group <- c(GSM3755687="Short",GSM3755688="Short",GSM3755689="Short",
  GSM3755690="Short",GSM3755691="Short",GSM3755692="Short",
  GSM3755693="HC",GSM3755694="HC",GSM3755695="HC",
  GSM3755696="Long",GSM3755697="Long",GSM3755698="Long",GSM3755699="Long")
mapping <- data.frame(barcode=character(), gsm=character(), group=character(), stringsAsFactors=FALSE)
for (gsm in gsm_list) {
  f <- list.files(file.path(raw,"barcodes"), pattern=paste0(gsm,"_.*barcodes"), full.names=TRUE)
  lines <- readLines(gzfile(f))
  mapping <- rbind(mapping, data.frame(barcode=lines, gsm=gsm, group=gsm_group[[gsm]], stringsAsFactors=FALSE))
}
mapping <- unique(mapping)
keep <- colnames(mtx) %in% mapping$barcode
mtx <- mtx[, keep, drop=FALSE]
cat("after mapping:", ncol(mtx), "cells\n")

obj <- CreateSeuratObject(counts=mtx, project="GSE130888", min.cells=3, min.features=1)
obj$gsm <- mapping$gsm[match(colnames(obj), mapping$barcode)]
obj$group <- factor(mapping$group[match(colnames(obj), mapping$barcode)], levels=c("HC","Short","Long"))

mt_genes <- grep("^MT-", rownames(obj), value=TRUE)
mt_df <- FetchData(obj, vars=mt_genes, layer="counts")
mt_counts <- rowSums(as.matrix(mt_df[, , drop=FALSE]))
obj[["percent.mt"]] <- mt_counts / obj$nCount_RNA * 100

qc <- subset(obj, subset = nFeature_RNA >= 200 & nFeature_RNA <= 6000 & percent.mt < 25)
cat("QC cells:", ncol(qc), "\n")
saveRDS(qc, file.path(root, "data/proc/gse130888_qc_current.rds"))

cat("\n=== 2) 标准化与聚类（resolution 0.6）===\n")
obj <- qc %>%
  NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA(npcs = 30)
obj <- FindNeighbors(obj, dims = 1:20) %>% FindClusters(resolution = 0.6)
cat("clusters:", length(unique(obj$seurat_clusters)), "\n")

cat("\n=== 3) 细胞类型注释（含 Plasma 模块）===\n")
markers <- list(
  B_cells     = c("CD79A","MS4A1","CD24","BLK","CCR7","CXCR5","CD40LG","IGHM","IGHG1"),
  T_cells     = c("CD3D","CD3E","CD8A","CD8B","TRAC"),
  Myeloid     = c("CD68","MRC1","CD14","FCGR3A","LYZ","C1QA"),
  Mesothelial = c("MSLN","UPK3B","UPK1A","KRT19","AQP1","CA9"),
  Plasma      = c("MZB1","JCHAIN","SDC1","XBP1","PRDM1","CD27"),
  Endothelial = c("PECAM1","VWF","EMCN","CLDN5")
)
fd <- GetAssayData(obj, assay="RNA", layer="data")
score_cols <- names(markers)
mod_scores <- matrix(0, nrow=ncol(obj), ncol=length(markers),
                     dimnames=list(colnames(obj), score_cols))
for (nm in names(markers)) {
  g <- intersect(markers[[nm]], rownames(fd))
  if (length(g)==0) { warning("no markers for ", nm); next }
  ex <- as.matrix(fd[g, , drop=FALSE])
  z <- t(scale(t(ex)))
  z[is.na(z)] <- 0
  mod_scores[, nm] <- colMeans(z)
}
cell_ct <- score_cols[apply(mod_scores, 1, which.max)]
obj$cell_type_cell <- cell_ct
cl_vec <- as.character(obj$seurat_clusters)
tab_cl <- table(cell_type=cell_ct, cluster=cl_vec)
ct_per_cluster <- rownames(tab_cl)[apply(as.matrix(tab_cl), 2, which.max)]
names(ct_per_cluster) <- colnames(tab_cl)
cat("cluster -> cell type:\n"); print(ct_per_cluster)
obj$cell_type <- unname(ct_per_cluster[cl_vec])
print(table(obj$cell_type, obj$group))

cat("\n=== 4) B/浆细胞亚群鉴别 ===\n")
# B 细胞标记 vs 浆细胞标记在"B_cells"簇中的表达
b_markers <- c("CD79A","MS4A1","CD24","BLK","CCR7","CD40LG","IGHM","IGHG1")
pl_markers <- c("MZB1","JCHAIN","SDC1","PRDM1","CD27","XBP1")
avail_b <- intersect(b_markers, rownames(obj))
avail_pl <- intersect(pl_markers, rownames(obj))
cat("B markers available:", paste(avail_b, collapse=","), "\n")
cat("Plasma markers available:", paste(avail_pl, collapse=","), "\n")

b_cells <- colnames(obj)[obj$cell_type == "B_cells"]
cat("B_cells cluster size:", length(b_cells), "cells\n")

# 每基因在 B 细胞簇的平均表达（log-normalized data）
fd_b <- FetchData(obj, vars=c(avail_b, avail_pl), cells=b_cells)
mat_b <- as.matrix(fd_b[, c(avail_b, avail_pl), drop=FALSE])
cat("\n--- B 细胞标记在 B_cells 簇的平均表达 ---\n")
b_avg <- colMeans(mat_b[, avail_b, drop=FALSE], na.rm=TRUE)
pl_avg_in_b <- colMeans(mat_b[, avail_pl, drop=FALSE], na.rm=TRUE)
cat(sprintf("  CD79A=%.3f  MS4A1=%.3f  CD24=%.3f  BLK=%.3f  CCR7=%.3f  CD40LG=%.3f  IGHM=%.3f  IGHG1=%.3f\n",
            b_avg["CD79A"], b_avg["MS4A1"], b_avg["CD24"], b_avg["BLK"], b_avg["CCR7"], b_avg["CD40LG"],
            b_avg["IGHM"], b_avg["IGHG1"]))
cat(sprintf("  MZB1=%.3f  JCHAIN=%.3f  SDC1=%.3f  PRDM1=%.3f  CD27=%.3f  XBP1=%.3f\n",
            pl_avg_in_b["MZB1"], pl_avg_in_b["JCHAIN"], pl_avg_in_b["SDC1"],
            pl_avg_in_b["PRDM1"], pl_avg_in_b["CD27"], pl_avg_in_b["XBP1"]))

# B 细胞簇中表达浆细胞标记的细胞比例
cat("\n--- B_cells 簇中浆细胞标记阳性细胞比例（counts>0）---\n")
cnt_b <- FetchData(obj, vars=c(avail_b, avail_pl), cells=b_cells, layer="counts")
mat_b_cnt <- as.matrix(cnt_b[, c(avail_b, avail_pl), drop=FALSE])
for (g in avail_pl) {
  pos <- colSums(mat_b_cnt[, g, drop=FALSE] > 0)
  cat(sprintf("  %s: %d/%d (%.1f%%) B_cells 表达\n", g, sum(pos), length(b_cells), sum(pos)/length(b_cells)*100))
}
for (g in avail_b) {
  pos <- colSums(mat_b_cnt[, g, drop=FALSE] > 0)
  cat(sprintf("  %s: %d/%d (%.1f%%) B_cells 表达\n", g, sum(pos), length(b_cells), sum(pos)/length(b_cells)*100))
}

# 全局：每个细胞 B 标记总分 vs 浆细胞标记总分
cat("\n--- 每细胞 B 标记 vs 浆细胞标记打分（全对象）---\n")
fd_all <- FetchData(obj, vars=c(avail_b, avail_pl), layer="data")
mat_all <- as.matrix(fd_all[, c(avail_b, avail_pl), drop=FALSE])
b_score <- rowSums(mat_all[, avail_b, drop=FALSE] > 0)
pl_score <- rowSums(mat_all[, avail_pl, drop=FALSE] > 0)
obj$b_score <- b_score
obj$pl_score <- pl_score
cat("B 标记阳性数分布（全对象）:\n"); print(table(b_score))
cat("浆细胞标记阳性数分布（全对象）:\n"); print(table(pl_score))
# B_cells 簇的 B/浆 标记得分对比
cat("\nB_cells 簇: B标记得分均值=", round(mean(b_score[obj$cell_type=="B_cells"]),2),
    " 浆标记得分均值=", round(mean(pl_score[obj$cell_type=="B_cells"]),2), "\n")

# 保存鉴别结果表
bpl_df <- data.frame(
  cluster = cl_vec,
  cell_type = obj$cell_type,
  b_marker_score = b_score,
  plasma_marker_score = pl_score,
  stringsAsFactors = FALSE
)
fwrite(bpl_df, file.path(root, "results/gse130888_b_plasma_scores.tsv"), sep="\t")

cat("\n=== 5) CD24 统计检验 ===\n")
if ("CD24" %in% rownames(obj)) {
  # 每细胞 CD24 表达（log-normalized data）
  fd_cd24 <- FetchData(obj, vars="CD24", layer="data")
  cd24_expr <- as.numeric(fd_cd24[, "CD24"])
  names(cd24_expr) <- rownames(fd_cd24)
  obj$cd24_expr <- cd24_expr[colnames(obj)]

  b_mask <- obj$cell_type == "B_cells"
  me_mask <- obj$cell_type == "Mesothelial"
  my_mask <- obj$cell_type == "Myeloid"
  t_mask <- obj$cell_type == "T_cells"

  cat("--- CD24 每细胞平均表达（log-normalized）---\n")
  cat(sprintf("  B_cells: %.3f (n=%d)\n", mean(cd24_expr[b_mask], na.rm=TRUE), sum(b_mask)))
  cat(sprintf("  Mesothelial: %.3f (n=%d)\n", mean(cd24_expr[me_mask], na.rm=TRUE), sum(me_mask)))
  cat(sprintf("  Myeloid: %.3f (n=%d)\n", mean(cd24_expr[my_mask], na.rm=TRUE), sum(my_mask)))
  cat(sprintf("  T_cells: %.3f (n=%d)\n", mean(cd24_expr[t_mask], na.rm=TRUE), sum(t_mask)))

  cat("\n--- CD24 表达细胞比例（counts>0）---\n")
  cnt_cd24 <- FetchData(obj, vars="CD24", layer="counts")
  cd24_pos <- as.numeric(cnt_cd24[, "CD24"] > 0)
  names(cd24_pos) <- rownames(cnt_cd24)
  cd24_pos <- cd24_pos[colnames(obj)]
  for (nm in c("B_cells","Mesothelial","Myeloid","T_cells")) {
    m <- obj$cell_type == nm
    cat(sprintf("  %s: %d/%d (%.1f%%) 表达 CD24\n", nm, sum(cd24_pos[m]), sum(m), sum(cd24_pos[m])/sum(m)*100))
  }

  cat("\n--- Wilcoxon 检验：CD24 表达值 B_cells vs 各类型 ---\n")
  cd24_b <- cd24_expr[b_mask]
  for (nm in c("Mesothelial","Myeloid","T_cells")) {
    m <- obj$cell_type == nm
    cd24_o <- cd24_expr[m]
    if (length(cd24_b) > 0 && length(cd24_o) > 0) {
      wt <- wilcox.test(cd24_b, cd24_o)
      cat(sprintf("  B_cells vs %s: W=%.1f, p=%.4f\n", nm, wt$statistic, wt$p.value))
    }
  }
  # 表达比例的 Fisher 精确检验（B vs 间皮）
  if (sum(b_mask) > 0 && sum(me_mask) > 0) {
    mat_f <- matrix(c(sum(cd24_pos[b_mask]), sum(!cd24_pos[b_mask]),
                      sum(cd24_pos[me_mask]), sum(!cd24_pos[me_mask])), nrow=2,
                    dimnames=list(c("CD24+","CD24-"), c("B_cells","Mesothelial")))
    cat("\n  Fisher 精确检验（表达比例 B vs 间皮）:\n"); print(mat_f)
    fisher <- fisher.test(mat_f)
    cat(sprintf("  OR=%.3f, p=%.4f\n", fisher$estimate, fisher$p.value))
  }

  cd24_df <- data.frame(
    cell_type = c("B_cells","Mesothelial","Myeloid","T_cells"),
    cd24_mean_expr = c(mean(cd24_expr[b_mask], na.rm=TRUE),
                       mean(cd24_expr[me_mask], na.rm=TRUE),
                       mean(cd24_expr[my_mask], na.rm=TRUE),
                       mean(cd24_expr[t_mask], na.rm=TRUE)),
    cd24_pos_frac = c(sum(cd24_pos[b_mask])/sum(b_mask),
                      sum(cd24_pos[me_mask])/sum(me_mask),
                      sum(cd24_pos[my_mask])/sum(my_mask),
                      sum(cd24_pos[t_mask])/sum(t_mask)),
    n_cells = c(sum(b_mask), sum(me_mask), sum(my_mask), sum(t_mask))
  )
  fwrite(cd24_df, file.path(root, "results/gse130888_cd24_stats.tsv"), sep="\t")
  cat("\nSaved results/gse130888_cd24_stats.tsv\n")
} else {
  cat("CD24 not available in object\n")
}

cat("\n=== 6) 保存分析对象 ===\n")
saveRDS(obj, file.path(root, "data/proc/gse130888_analyzed_current.rds"))
cat("Saved: data/proc/gse130888_analyzed_current.rds\n")
