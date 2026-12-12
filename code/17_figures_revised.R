# 17_figures_revised.R
# Figures for the re-analysis manuscript (revised, TBI-free).
#   Fig 3: GSE130888 single-cell attribution (UMAP + B-cell hub genes + CD24)
#   Fig 4: dialysis-age gradient (single-cell B-cell fraction + bulk ssGSEA score)
# Run from the project root: tbi_peritoneum_bioinfo/

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

dir_res <- "results"
dir_fig <- "figures"

obj <- readRDS("data/proc/gse130888_analyzed.rds")
emb <- as.matrix(Embeddings(obj, "umap"))

ct_cols <- c(B_cells = "#D73E3E", T_cells = "#3B6EA5",
             Myeloid = "#8C7A5B", Mesothelial = "#5AA469")

## ---------------- Figure 3: single-cell attribution ----------------
png(file.path(dir_fig, "fig3_scrna_gse130888.png"),
    width = 2400, height = 2000, res = 300)
par(mfrow = c(2, 2), mar = c(3.5, 3.5, 2.5, 1))

# (a) UMAP by cluster
cl_vec <- as.character(obj$seurat_clusters)
cl_ids <- sort(unique(cl_vec))
cl_cols <- setNames(rainbow(length(cl_ids)), cl_ids)
plot(emb[, 1], emb[, 2], col = cl_cols[cl_vec], pch = 19, cex = 0.55,
     xlab = "", ylab = "", xaxt = "n", yaxt = "n",
     main = "UMAP by cluster (12 clusters)")

# (b) UMAP by annotated cell type
ct_vec <- obj$cell_type
plot(emb[, 1], emb[, 2], col = ct_cols[ct_vec], pch = 19, cex = 0.55,
     xlab = "", ylab = "", xaxt = "n", yaxt = "n",
     main = "UMAP by annotated cell type")
legend("topright", legend = c("B cells", "T cells", "Myeloid", "Mesothelial"),
       col = unname(ct_cols), pch = 19, cex = 0.8, bty = "n")

# (c) hub gene expression in the B-cell cluster
hub <- fread(file.path(dir_res, "gse130888_hub_genes_Bcells.tsv"))
hub$gene <- factor(hub$gene, levels = rev(hub$gene))
barplot(hub$avg_expr_Bcells, names.arg = hub$gene, las = 2,
        col = "#D73E3E", ylim = c(0, max(hub$avg_expr_Bcells) * 1.15),
        main = "B-cell cluster: hub gene expression",
        cex.names = 0.75)

# (d) CD24 expression by cell type
cd <- fread(file.path(dir_res, "gse130888_cd24_by_celltype.tsv"))
cd$cell_type <- factor(cd$cell_type,
                       levels = c("B-cells", "Mesothelial", "Myeloid", "T-cells"))
barplot(cd$cd24_avg, names.arg = as.character(cd$cell_type), las = 2,
        col = "#5AA469", ylim = c(0, max(cd$cd24_avg) * 1.15),
        main = "CD24 expression by cell type", cex.names = 0.8)
dev.off()

## ---------------- Figure 4: dialysis-age gradient ----------------
g1 <- fread(file.path(dir_res, "gse130888_bcell_fraction_per_sample.tsv"))
g1$group <- factor(g1$group,
                   levels = c("HC", "Short", "Long"),
                   labels = c("Healthy control", "Short-term PD", "Long-term PD"))
gcol <- c("Healthy control" = "grey65", "Short-term PD" = "#3B6EA5",
          "Long-term PD" = "#D73E3E")

g2 <- fread(file.path(dir_res, "gse125498_bcell_ssgsea_per_sample.tsv"))
g2$group <- factor(g2$group,
                   levels = c("Short", "Long"),
                   labels = c("Short-term PD", "Long-term PD"))

png(file.path(dir_fig, "fig4_bcell_gradient.png"),
    width = 2600, height = 1300, res = 300)
par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1))

# (a) single-cell B-cell fraction per sample
x1 <- as.numeric(g1$group)
ymax <- max(g1$b_frac, na.rm = TRUE) * 1.35
plot(x1, g1$b_frac, col = gcol[g1$group], pch = 19,
     xlim = c(0.5, 3.5), ylim = c(0, ymax),
     xaxt = "n", xlab = "", ylab = "B-cell fraction",
     main = "GSE130888: per-sample B-cell fraction")
axis(1, at = 1:3, labels = levels(g1$group))
for (lev in levels(g1$group)) {
  idx <- which(g1$group == lev)
  m <- mean(g1$b_frac[idx])
  lines(c(min(x1[idx]), max(x1[idx])), c(m, m), col = gcol[lev], lwd = 2.5)
}

# (b) bulk B-cell ssGSEA score per sample
x2 <- as.numeric(g2$group)
ymin <- min(g2$bcell_ssGSEA, na.rm = TRUE)
ymax2 <- max(g2$bcell_ssGSEA, na.rm = TRUE)
pad <- (ymax2 - ymin) * 0.12
plot(x2, g2$bcell_ssGSEA, col = gcol[g2$group], pch = 19,
     xlim = c(0.5, 2.5), ylim = c(ymin - pad, ymax2 + pad),
     xaxt = "n", xlab = "", ylab = "B-cell ssGSEA score",
     main = "GSE125498: per-sample B-cell ssGSEA score")
axis(1, at = 1:2, labels = levels(g2$group))
for (lev in levels(g2$group)) {
  idx <- which(g2$group == lev)
  m <- mean(g2$bcell_ssGSEA[idx])
  lines(c(min(x2[idx]), max(x2[idx])), c(m, m), col = gcol[lev], lwd = 2.5)
}
dev.off()

cat("Figures written:\n")
cat(" - figures/fig3_scrna_gse130888.png\n")
cat(" - figures/fig4_bcell_gradient.png\n")
