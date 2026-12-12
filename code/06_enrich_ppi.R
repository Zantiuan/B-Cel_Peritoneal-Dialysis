suppressPackageStartupMessages({ library(data.table); library(clusterProfiler); library(org.Hs.eg.db); library(igraph) })
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
set.seed(42)

integ <- readRDS(file.path(root,"data/proc/integration.rds"))
per_sig <- integ$per
genes <- unique(per_sig$gene)
genes <- genes[!is.na(genes) & genes!="" & genes!="character(0)"]
cat("Core genes (peritoneum DEG):", length(genes), "\n")

# 基因符号 -> Entrez
eg <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
cat("mapped Entrez:", nrow(eg), "\n")
entrez <- eg$ENTREZID

# GO / KEGG
go <- enrichGO(gene=entrez, OrgDb=org.Hs.eg.db, keyType="ENTREZID",
               ont="ALL", pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.2, readable=TRUE)
kegg <- enrichKEGG(gene=entrez, organism="hsa", pAdjustMethod="BH", pvalueCutoff=0.05)
cat("GO terms:", nrow(as.data.frame(go)), " KEGG:", nrow(as.data.frame(kegg)), "\n")
if (nrow(as.data.frame(go))>0) {
  fwrite(as.data.table(as.data.frame(go)), file.path(root,"results/GO_peritoneum_DEG.tsv"), sep="\t")
  cat("Top GO:\n"); print(head(as.data.frame(go)[,c("Description","p.adjust","Count")],12))
}
if (nrow(as.data.frame(kegg))>0) {
  fwrite(as.data.table(as.data.frame(kegg)), file.path(root,"results/KEGG_peritoneum_DEG.tsv"), sep="\t")
  cat("Top KEGG:\n"); print(head(as.data.frame(kegg)[,c("Description","p.adjust","Count")],12))
}

# ===== PPI：用 STRING 官网 API 取相互作用 =====
cat("\n=== STRING PPI ===\n")
library(httr); library(jsonlite)
string_api <- "https://string-db.org/api/json/network"
# 分批（STRING 限制）
symbols <- unique(eg$SYMBOL[eg$ENTREZID %in% entrez])
ppi_list <- list()
for (i in seq(1, length(symbols), by=100)) {
  batch <- symbols[i:min(i+99,length(symbols))]
  body <- list(identifiers=paste(batch, collapse="\r\n"), species=9606,
               required_score=400, caller_identity="workbuddy_mr")
  resp <- try(POST(string_api, body=body, timeout(60)), silent=TRUE)
  if (inherits(resp,"try-error") || http_status(resp)$category!="Success") { cat("  batch",i,"failed\n"); next }
  js <- try(fromJSON(content(resp,"text",encoding="UTF-8")), silent=TRUE)
  if (!inherits(js,"try-error") && nrow(js)>0) ppi_list[[length(ppi_list)+1]] <- js
}
if (length(ppi_list)>0) {
  ppi <- rbindlist(ppi_list)
  fwrite(ppi, file.path(root,"results/STRING_ppi.tsv"), sep="\t")
  cat("  PPI edges:", nrow(ppi), "\n")
  # 构建网络算度数
  g <- graph_from_data_frame(ppi[,.(preferredName_A,preferredName_B,score)], directed=FALSE)
  deg <- degree(g)
  top <- names(sort(deg, decreasing=TRUE))[1:15]
  cat("  Top hub by degree:", paste(top, collapse=","), "\n")
  fwrite(data.table(gene=names(deg), degree=as.integer(deg))[order(-degree)],
         file.path(root,"results/PPI_degree.tsv"), sep="\t")
  saveRDS(g, file.path(root,"data/proc/ppi_graph.rds"))
} else {
  cat("  STRING PPI failed (network/API); will note in report\n")
}
