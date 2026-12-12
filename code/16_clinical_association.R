# 临床关联分析：B 细胞签名评分与透析龄梯度的关联
# 数据源1: GSE125498（腹膜，long n=13 vs short n=20）—— bulk ssGSEA 评分
# 数据源2: GSE130888（腹膜单细胞，HC/Short/Long）—— B 细胞丰度梯度
# 说明：逐样本 PET/转运/腹膜炎史参数不可得，以可获得的透析龄分组梯度作为临床关联维度
suppressPackageStartupMessages({
  library(data.table); library(GSVA); library(limma)
})
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
set.seed(42)

# ---------- 1) GSE125498: B 细胞签名 ssGSEA 评分 ----------
cat("=== GSE125498 B-cell signature ssGSEA ===\n")
pe <- readRDS(file.path(root, "data/proc/GSE125498_proc.rds"))
expr <- pe$expr; grp <- pe$grp; gene_sym <- pe$gene_sym
cat("samples:", ncol(expr), "| groups:", paste(names(table(grp)), table(grp), collapse=" / "), "\n")

# B 细胞签名基因（DEA 中 long vs short 显著上调的 B 细胞基因 + 经典标记）
bcell_sig <- c("CD79A","CD79B","MS4A1","CD24","BLK","CCR7","CXCR5","CD40LG","IGHM","IGHG1")
expr_n <- normalizeBetweenArrays(expr, method = "quantile")

# 按基因符号对多 probe 取均值，得到基因级表达矩阵（基因为行、样本为列）
gene_sym_clean <- gene_sym[!is.na(gene_sym) & gene_sym != ""]
gene_mat <- do.call(rbind, lapply(unique(gene_sym_clean), function(g) {
  rows <- which(gene_sym_clean == g)
  v <- colMeans(expr_n[rows, , drop = FALSE])
  names(v) <- colnames(expr)
  v
}))
gene_names <- unique(gene_sym_clean)
rownames(gene_mat) <- gene_names
cat("gene-level matrix:", nrow(gene_mat), "genes x", ncol(gene_mat), "samples\n")

# ssGSEA：单基因集（gset.idx.list 传基因名标识符，由 gsva 内部映射到行索引）
sig_idx <- intersect(bcell_sig, rownames(gene_mat))
cat("B-cell signature genes found in data:", length(sig_idx), "/", length(bcell_sig), "\n")
ss <- gsva(gene_mat, gset.idx.list = list(B_cells = sig_idx),
          method = "ssgsea", verbose = FALSE)
b_score <- as.numeric(ss["B_cells", ])   # gsva 返回矩阵：行=基因集，列=样本
b_df <- data.table(sample = colnames(expr), group = grp, bcell_ssGSEA = as.numeric(b_score))
b_df <- b_df[order(group, sample)]
cat("per-sample B-cell ssGSEA:\n"); print(b_df)
fwrite(b_df, file.path(root, "results/gse125498_bcell_ssgsea_per_sample.tsv"), sep = "\t")

# 组间检验：Long vs Short
b_by_group <- split(b_df$bcell_ssGSEA, b_df$group)
wt <- wilcox.test(b_by_group$Long, b_by_group$Short)
tt <- t.test(b_by_group$Long, b_by_group$Short)
cat(sprintf("Wilcoxon Long vs Short: W = %.1f, p = %.4f\n", wt$statistic, wt$p.value))
cat(sprintf("Welch t Long vs Short: t = %.3f, p = %.4f\n", tt$statistic, tt$p.value))
cat(sprintf("mean: Long = %.3f, Short = %.3f, diff = %.3f\n",
            mean(b_by_group$Long), mean(b_by_group$Short),
            mean(b_by_group$Long) - mean(b_by_group$Short)))

b_summary <- b_df[, .(mean_score = mean(bcell_ssGSEA), sd_score = sd(bcell_ssGSEA),
                      n_samples = .N), by = group]
b_summary[, group := factor(group, levels = c("Long","Short"))]
b_summary <- b_summary[order(group)]
fwrite(b_summary, file.path(root, "results/gse125498_bcell_ssgsea_summary.tsv"), sep = "\t")
cat("summary:\n"); print(b_summary)

# ---------- 2) GSE130888: B 细胞丰度梯度（已算结果，整合引用） ----------
cat("\n=== GSE130888 B-cell fraction gradient (from single-cell analysis) ===\n")
sc <- fread(file.path(root, "results/gse130888_bcell_fraction_summary.tsv"))
print(sc)

# ---------- 3) 整合：透析龄梯度上 B 细胞信号的一致性 ----------
cat("\n=== Integrated clinical association: B-cell signal vs dialysis-age gradient ===\n")
integrated <- data.frame(
  data_source = c("GSE125498 (bulk ssGSEA)", "GSE125498 (bulk ssGSEA)",
                  "GSE130888 (single-cell fraction)", "GSE130888 (single-cell fraction)",
                  "GSE130888 (single-cell fraction)"),
  group = c("Long", "Short", "Long", "Short", "HC"),
  metric = c("B-cell ssGSEA", "B-cell ssGSEA", "B-cell fraction", "B-cell fraction", "B-cell fraction"),
  mean = c(mean(b_by_group$Long), mean(b_by_group$Short),
           sc[sc$group == "Long", mean_frac], sc[sc$group == "Short", mean_frac],
           sc[sc$group == "HC", mean_frac]),
  n = c(nrow(b_df[b_df$group == "Long"]), nrow(b_df[b_df$group == "Short"]),
        sc[sc$group == "Long", n_samples], sc[sc$group == "Short", n_samples],
        sc[sc$group == "HC", n_samples])
)
print(integrated)
fwrite(integrated, file.path(root, "results/bcell_clinical_association_integrated.tsv"), sep = "\t")
cat("\nSaved: results/bcell_clinical_association_integrated.tsv\n")
