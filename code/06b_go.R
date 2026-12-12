suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db); library(data.table) })
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
integ <- readRDS(file.path(root,"data/proc/integration.rds"))
genes <- unique(integ$per$gene); genes <- genes[!is.na(genes)&genes!=""&genes!="character(0)"]
eg <- bitr(genes, "SYMBOL","ENTREZID",org.Hs.eg.db)
allgo <- list()
for (ont in c("BP","MF","CC")) {
  g <- enrichGO(gene=eg$ENTREZID, OrgDb=org.Hs.eg.db, keyType="ENTREZID",
                ont=ont, pAdjustMethod="BH", pvalueCutoff=0.1, qvalueCutoff=0.3, readable=TRUE)
  df <- as.data.frame(g)
  cat(ont, "terms:", nrow(df), "\n")
  if (nrow(df)>0) { allgo[[ont]] <- data.table(ont=ont, as.data.table(df)) }
  if (nrow(df)>0) cat("  top:", paste(head(df$Description,6),collapse=" | "),"\n")
}
if (length(allgo)>0) {
  goall <- rbindlist(allgo, use.names=TRUE, fill=TRUE)
  fwrite(goall, file.path(root,"results/GO_peritoneum_DEG.tsv"), sep="\t")
}
