# 22_pseudobulk_validation.R
# 独立验证：将 GSE125498 导出的 B 细胞签名，在独立数据集 GSE130888 的
# pseudobulk（伪批量）表达谱上评分，检验其沿透析龄梯度（HC < Short < Long）的方向。
# 目的：打破"签名来自同一对比、又在同批样本上打分"的循环论证，提供独立数据集层面的样本级检验。
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(GSVA)
})
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
set.seed(42)

cat("=== 1) 加载已分析对象（7,950 细胞）===\n")
obj <- readRDS(file.path(root, "data/proc/gse130888_analyzed_current.rds"))
cat("cells:", ncol(obj), "\n")

# ---------- 2) 构建 pseudobulk 计数矩阵（基因 × 样本）----------
# 使用 Seurat 原生 AggregateExpression，稳健完成伪批量汇总
cat("\n=== 2) Pseudobulk construction (AggregateExpression) ===\n")
gsm <- as.character(obj$gsm)
pb_obj <- AggregateExpression(obj, assays = "RNA", group.by = "gsm")
pb_cnts <- pb_obj$RNA   # genes x pseudobulk samples (dgCMatrix)
pb_gsm <- colnames(pb_cnts)
cat("pseudobulk matrix:", nrow(pb_cnts), "genes x", ncol(pb_cnts), "samples\n")

# 每样本细胞数（独立于闭包计算）
n_cells_per_gsm <- table(gsm)
n_cells_per_gsm <- n_cells_per_gsm[pb_gsm]
names(n_cells_per_gsm) <- pb_gsm
cat("cells per sample:\n"); print(as.integer(n_cells_per_gsm))

# 样本分组
pb_group <- as.character(obj$group[match(pb_gsm, gsm)])
stopifnot(!any(is.na(pb_group)))
cat("group counts in pseudobulk:\n"); print(table(pb_group))

pb <- pb_cnts
rownames(pb) <- rownames(pb_cnts)
colnames(pb) <- pb_gsm

# ---------- 3) 库大小归一化 + log 归一化 ----------
cat("\n=== 3) Normalization ===\n")
libsize <- Matrix::colSums(pb)
cat("library sizes:\n"); print(libsize)
pb_dense <- as.matrix(pb)   # 17109 x 13，转稠密便于归一化与评分
cat("dim(pb_dense):", paste(dim(pb_dense), collapse="x"), "\n")
cat("rownames head:", head(rownames(pb_dense), 3), "\n")
cat("colnames head:", head(colnames(pb_dense), 3), "\n")
cpm <- pb_dense / libsize * 1e6
logcpm <- log1p(cpm)
rownames(logcpm) <- rownames(pb)

# ---------- 4) B 细胞签名评分（与 bulk 同一签名）----------
cat("\n=== 4) B-cell signature scoring on pseudobulk ===\n")
bcell_sig <- c("CD79A","CD79B","MS4A1","CD24","BLK","CCR7","CXCR5","CD40LG","IGHM","IGHG1")
sig_genes <- intersect(bcell_sig, rownames(logcpm))
cat("signature genes present in pseudobulk:", length(sig_genes), "/", length(bcell_sig), "\n")
cat(sig_genes, "\n")
# 检查表达水平，剔除几乎不表达的基因（避免噪声）
# sig_sub 为 基因 x 样本，按基因取跨样本均值用 rowMeans
sig_sub <- logcpm[sig_genes, , drop = FALSE]
cat("dim(sig_sub):", paste(dim(sig_sub), collapse="x"), "\n")
expr_mean <- rowMeans(sig_sub, na.rm = TRUE)
cat("length(expr_mean):", length(expr_mean), "\n")
cat("mean logCPM per signature gene:\n"); print(expr_mean)
keep_sig <- sig_genes[expr_mean > 0.1]
cat("genes retained (mean logCPM > 0.1):", length(keep_sig), "\n")
if (length(keep_sig) == 0) {
  cat("WARNING: no signature genes above threshold; using all present signature genes.\n")
  keep_sig <- sig_genes
}
cat("keep_sig:", paste(keep_sig, collapse=", "), "\n")

# ssGSEA 单基因集评分
ss <- gsva(logcpm, gset.idx.list = list(B_cells = keep_sig),
          method = "ssgsea", verbose = FALSE)
pb_score <- as.numeric(ss["B_cells", ])
names(pb_score) <- colnames(pb)
# 并行计算签名基因平均 logCPM（稳健性对照）
keep_sub <- logcpm[keep_sig, , drop = FALSE]
cat("keep_sub dim:", paste(dim(keep_sub), collapse="x"), "\n")
pb_mean <- colMeans(keep_sub, na.rm = TRUE)
names(pb_mean) <- colnames(pb)

pb_df <- data.table(gsm = colnames(pb),
                    group = pb_group,
                    n_cells = as.numeric(n_cells_per_gsm),
                    bcell_ssGSEA = as.numeric(pb_score),
                    bcell_mean_logcpm = as.numeric(pb_mean))
pb_df <- pb_df[order(group, gsm)]
print(pb_df)
fwrite(pb_df, file.path(root, "results/gse130888_pseudobulk_bcell_score.tsv"), sep="\t")

# ---------- 5) 透析龄梯度检验（HC < Short < Long）----------
cat("\n=== 5) Dialysis-age gradient tests on pseudobulk B-cell score ===\n")
for (metric in c("bcell_ssGSEA","bcell_mean_logcpm")) {
  x <- pb_df[[metric]]
  g <- pb_df$group
  cat("\n---", metric, "---\n")
  kw <- kruskal.test(x, g)
  cat(sprintf("Kruskal-Wallis: H = %.3f, p = %.4f\n", kw$statistic, kw$p.value))

  # JT 趋势检验（精确置换，全枚举）
  gi <- match(g, c("HC","Short","Long"))
  idx_hc <- which(gi==1); idx_sh <- which(gi==2); idx_lo <- which(gi==3)
  u1 <- sum(sapply(x[idx_hc], function(v) sum(x[idx_sh] > v) + 0.5*sum(x[idx_sh] == v)))
  u2 <- sum(sapply(x[idx_hc], function(v) sum(x[idx_lo] > v) + 0.5*sum(x[idx_lo] == v)))
  u3 <- sum(sapply(x[idx_sh], function(v) sum(x[idx_lo] > v) + 0.5*sum(x[idx_lo] == v)))
  J_obs <- u1 + u2 + u3
  cat(sprintf("JT observed J = %d\n", J_obs))

  ns <- table(g)[c("HC","Short","Long")]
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
  wt <- wilcox.test(x[idx_lo], x[idx_sh])
  cat(sprintf("Long vs Short Wilcoxon: W = %.1f, p = %.4f\n", wt$statistic, wt$p.value))

  cat(sprintf("group means: HC = %.4f, Short = %.4f, Long = %.4f\n",
              mean(x[gi==1]), mean(x[gi==2]), mean(x[gi==3])))
}

# ---------- 6) 汇总表 ----------
cat("\n=== 6) Summary table ===\n")
sum_df <- pb_df[, .(mean_score = mean(bcell_ssGSEA),
                    mean_logcpm = mean(bcell_mean_logcpm),
                    n_samples = .N), by = group]
sum_df[, group := factor(group, levels = c("HC","Short","Long"))]
sum_df <- sum_df[order(group)]
print(sum_df)
fwrite(sum_df, file.path(root, "results/gse130888_pseudobulk_bcell_summary.tsv"), sep="\t")
cat("\nSaved: results/gse130888_pseudobulk_bcell_score.tsv, _summary.tsv\n")
cat("Pseudobulk independent validation done.\n")
