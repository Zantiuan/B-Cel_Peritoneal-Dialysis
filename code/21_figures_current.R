# 21_figures_current.R — 基于当前 QC（7,950 细胞）重算单细胞结果并重画 fig3/fig4
# 含：RunUMAP、每样本 B 细胞比例、JT 趋势检验、hub 表达、CD24 表、绘图
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(magrittr)
})
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
set.seed(42)

cat("=== 1) 加载当前分析对象并跑 UMAP ===\n")
obj <- readRDS(file.path(root, "data/proc/gse130888_analyzed_current.rds"))
cat("cells:", ncol(obj), " clusters:", length(unique(obj$seurat_clusters)), "\n")
obj <- RunUMAP(obj, dims = 1:20, seed.use = 42)
emb <- as.matrix(Embeddings(obj, "umap"))

cat("\n=== 2) 每样本 B 细胞比例 ===\n")
b_all <- obj$cell_type == "B_cells"
b_by_gsm <- tapply(b_all, obj$gsm, mean)
b_df <- data.table(gsm = names(b_by_gsm),
                   group = as.character(obj$group[match(names(b_by_gsm), obj$gsm)]),
                   b_frac = as.numeric(b_by_gsm))
b_df <- b_df[order(group, gsm)]
print(b_df)
fwrite(b_df, file.path(root, "results/gse130888_bcell_fraction_per_sample.tsv"), sep="\t")

b_summary <- b_df[, .(mean_frac = mean(b_frac), sd_frac = sd(b_frac), n_samples = .N), by = group]
b_summary[, group := factor(group, levels = c("HC","Short","Long"))]
b_summary <- b_summary[order(group)]
print(b_summary)
fwrite(b_summary, file.path(root, "results/gse130888_bcell_fraction_summary.tsv"), sep="\t")

cat("\n=== 3) 组间趋势检验（KW + JT 精确置换）===\n")
b_by_group <- split(b_df$b_frac, b_df$group)
kw <- kruskal.test(b_df$b_frac, b_df$group)
cat(sprintf("Kruskal-Wallis: H = %.3f, p = %.4f\n", kw$statistic, kw$p.value))

# JT 趋势检验：先算观测分组下的 J 统计量，再精确置换枚举求 p
x <- b_df$b_frac
g <- b_df$group
gi <- match(g, c("HC","Short","Long"))
idx_hc <- which(gi==1); idx_sh <- which(gi==2); idx_lo <- which(gi==3)
u1 <- sum(sapply(x[idx_hc], function(v) sum(x[idx_sh] > v) + 0.5*sum(x[idx_sh] == v)))
u2 <- sum(sapply(x[idx_hc], function(v) sum(x[idx_lo] > v) + 0.5*sum(x[idx_lo] == v)))
u3 <- sum(sapply(x[idx_sh], function(v) sum(x[idx_lo] > v) + 0.5*sum(x[idx_lo] == v)))
J_obs <- u1 + u2 + u3
cat(sprintf("JT observed J = %d\n", J_obs))

# 精确置换 p：枚举所有分组分配，统计 J >= J_obs 的比例
ns <- table(g)[c("HC","Short","Long")]
cat("computing exact JT p (full enumeration)...\n")
n <- length(x)
cnt_ge <- 0; total <- 0
hc_pos <- combn(n, ns[1])
for (i in seq_len(ncol(hc_pos))) {
  rem1 <- setdiff(1:n, hc_pos[, i])
  sh_pos <- combn(length(rem1), ns[2])
  for (j in seq_len(ncol(sh_pos))) {
    idx_hc <- hc_pos[, i]; idx_sh <- rem1[sh_pos[, j]]
    idx_lo <- setdiff(1:n, c(idx_hc, idx_sh))
    u1 <- sum(sapply(x[idx_hc], function(v) sum(x[idx_sh] > v) + 0.5*sum(x[idx_sh] == v)))
    u2 <- sum(sapply(x[idx_hc], function(v) sum(x[idx_lo] > v) + 0.5*sum(x[idx_lo] == v)))
    u3 <- sum(sapply(x[idx_sh], function(v) sum(x[idx_lo] > v) + 0.5*sum(x[idx_lo] == v)))
    Jj <- u1 + u2 + u3
    if (Jj >= J_obs) cnt_ge <- cnt_ge + 1
    total <- total + 1
  }
}
jt_p <- cnt_ge / total
cat(sprintf("JT: J_obs = %d, exact p = %.4f (over %d partitions)\n", J_obs, jt_p, total))
wt <- wilcox.test(b_by_group$Long, b_by_group$Short)
cat(sprintf("Long vs Short Wilcoxon: W = %.1f, p = %.4f\n", wt$statistic, wt$p.value))

trend_df <- data.frame(test = c("Kruskal-Wallis", "Jonckheere-Terpstra exact", "Long vs Short Wilcoxon"),
                       statistic = c(format(kw$statistic, digits=3), as.character(J_obs), format(wt$statistic, digits=1)),
                       p_value = c(format(kw$p.value, digits=4), format(jt_p, digits=4), format(wt$p.value, digits=4)))
fwrite(trend_df, file.path(root, "results/gse130888_bcell_trend_tests.tsv"), sep="\t")

cat("\n=== 4) hub 基因在 B/浆细胞簇的表达 ===\n")
hubs <- intersect(c("CD79A","JCHAIN","MS4A1","IGHM","IGHG1","CD24","CCR7","BLK","MZB1"), rownames(obj))
b_cells <- colnames(obj)[obj$cell_type == "B_cells"]
cat("B/plasma cluster size:", length(b_cells), "cells\n")
fd_hub <- FetchData(obj, vars = hubs, cells = b_cells, layer = "data")
hub_mat <- as.matrix(fd_hub[, hubs, drop=FALSE])
hub_avg <- colMeans(hub_mat, na.rm=TRUE)
hub_df <- data.frame(gene = colnames(hub_mat), avg_expr_Bcells = as.numeric(hub_avg))
hub_df <- hub_df[order(-hub_df$avg_expr_Bcells), ]
print(hub_df)
fwrite(hub_df, file.path(root, "results/gse130888_hub_genes_Bcells.tsv"), sep="\t")

cat("\n=== 5) CD24 表（按细胞类型）===\n")
fd_cd24 <- FetchData(obj, vars="CD24", layer="data")
cd24_expr <- as.numeric(fd_cd24[, "CD24"])
names(cd24_expr) <- rownames(fd_cd24)
cd24_expr <- cd24_expr[colnames(obj)]
cnt_cd24 <- FetchData(obj, vars="CD24", layer="counts")
cd24_pos <- as.numeric(cnt_cd24[, "CD24"] > 0)
names(cd24_pos) <- rownames(cnt_cd24)
cd24_pos <- cd24_pos[colnames(obj)]
ct_types <- c("B_cells","Mesothelial","Myeloid","T_cells")
cd24_df <- data.frame(
  cell_type = ct_types,
  cd24_avg = sapply(ct_types, function(nm) mean(cd24_expr[obj$cell_type==nm], na.rm=TRUE)),
  cd24_pos_frac = sapply(ct_types, function(nm) sum(cd24_pos[obj$cell_type==nm])/sum(obj$cell_type==nm)),
  n_cells = sapply(ct_types, function(nm) sum(obj$cell_type==nm))
)
print(cd24_df)
fwrite(cd24_df, file.path(root, "results/gse130888_cd24_by_celltype.tsv"), sep="\t")

cat("\n=== 6) 重画 Figure 3 ===\n")
ct_cols <- c(B_cells = "#D73E3E", T_cells = "#3B6EA5",
             Myeloid = "#8C7A5B", Mesothelial = "#5AA469")
dir_fig <- file.path(root, "figures")

png(file.path(dir_fig, "fig3_scrna_gse130888.png"), width=2400, height=2000, res=300)
par(mfrow = c(2, 2), mar = c(3.5, 3.5, 2.5, 1))

cl_vec <- as.character(obj$seurat_clusters)
cl_ids <- sort(unique(cl_vec))
cl_cols <- setNames(rainbow(length(cl_ids)), cl_ids)
plot(emb[,1], emb[,2], col=cl_cols[cl_vec], pch=19, cex=0.55,
     xlab="", ylab="", xaxt="n", yaxt="n", main="UMAP by cluster (12 clusters)")

ct_vec <- obj$cell_type
plot(emb[,1], emb[,2], col=ct_cols[ct_vec], pch=19, cex=0.55,
     xlab="", ylab="", xaxt="n", yaxt="n", main="UMAP by annotated cell type")
legend("topright", legend=c("B/plasma", "T", "Myeloid", "Mesothelial"),
       col=unname(ct_cols), pch=19, cex=0.8, bty="n")

hub_plot <- hub_df[hub_df$gene %in% c("CD79A","JCHAIN","MS4A1","IGHM","IGHG1","CD24","CCR7","BLK","MZB1"), ]
hub_plot$gene <- factor(hub_plot$gene, levels=rev(hub_plot$gene))
barplot(hub_plot$avg_expr_Bcells, names.arg=hub_plot$gene, las=2,
        col="#D73E3E", ylim=c(0, max(hub_plot$avg_expr_Bcells)*1.15),
        main="B/plasma cluster: marker expression", cex.names=0.7)

cd <- cd24_df
cd$cell_type <- factor(cd$cell_type, levels=c("B_cells","Mesothelial","Myeloid","T_cells"))
barplot(cd$cd24_avg, names.arg=c("B/plasma","Mesothelial","Myeloid","T"), las=2,
        col="#5AA469", ylim=c(0, max(cd$cd24_avg)*1.15),
        main="CD24 expression by cell type", cex.names=0.8)
dev.off()

cat("\n=== 7) 重画 Figure 4 ===\n")
g1 <- fread(file.path(root, "results/gse130888_bcell_fraction_per_sample.tsv"))
g1$group <- factor(g1$group, levels=c("HC","Short","Long"),
                   labels=c("Healthy control","Short-term PD","Long-term PD"))
gcol <- c("Healthy control"="grey65", "Short-term PD"="#3B6EA5", "Long-term PD"="#D73E3E")
g2 <- fread(file.path(root, "results/gse125498_bcell_ssgsea_per_sample.tsv"))
g2$group <- factor(g2$group, levels=c("Short","Long"), labels=c("Short-term PD","Long-term PD"))

png(file.path(dir_fig, "fig4_bcell_gradient.png"), width=2600, height=1300, res=300)
par(mfrow=c(1,2), mar=c(4,4,2.5,1))

x1 <- as.numeric(g1$group)
ymax <- max(g1$b_frac, na.rm=TRUE)*1.35
plot(x1, g1$b_frac, col=gcol[g1$group], pch=19, xlim=c(0.5,3.5), ylim=c(0,ymax),
     xaxt="n", xlab="", ylab="B-cell fraction", main="GSE130888: per-sample B-cell fraction")
axis(1, at=1:3, labels=levels(g1$group))
for (lev in levels(g1$group)) {
  idx <- which(g1$group==lev)
  m <- mean(g1$b_frac[idx])
  lines(c(min(x1[idx]), max(x1[idx])), c(m,m), col=gcol[lev], lwd=2.5)
}

x2 <- as.numeric(g2$group)
ymin <- min(g2$bcell_ssGSEA, na.rm=TRUE); ymax2 <- max(g2$bcell_ssGSEA, na.rm=TRUE)
pad <- (ymax2-ymin)*0.12
plot(x2, g2$bcell_ssGSEA, col=gcol[g2$group], pch=19, xlim=c(0.5,2.5), ylim=c(ymin-pad,ymax2+pad),
     xaxt="n", xlab="", ylab="B-cell ssGSEA score", main="GSE125498: per-sample B-cell ssGSEA score")
axis(1, at=1:2, labels=levels(g2$group))
for (lev in levels(g2$group)) {
  idx <- which(g2$group==lev)
  m <- mean(g2$bcell_ssGSEA[idx])
  lines(c(min(x2[idx]), max(x2[idx])), c(m,m), col=gcol[lev], lwd=2.5)
}
dev.off()

# 保存带 UMAP 的对象供后续使用
saveRDS(obj, file.path(root, "data/proc/gse130888_analyzed_current.rds"))
cat("\nDone. Figures + results updated for 7,950-cell QC.\n")
cat(sprintf("Trend: KW p=%.4f, JT exact p=%.4f\n", kw$p.value, jt_p))
