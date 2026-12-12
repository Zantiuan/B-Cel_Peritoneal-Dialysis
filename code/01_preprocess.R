suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(limma); library(data.table) })
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
set.seed(42)

# ============ 1) 腹膜侧 GSE125498 ============
cat("=== Processing GSE125498 (peritoneum) ===\n")
f1 <- file.path(root, "data/raw/GSE125498_series_matrix.txt.gz")
es <- getGEO(filename = f1, GSEMatrix = TRUE, getGPL = FALSE)
gset <- if (is.list(es)) es[[1]] else es
pd <- pData(gset)
expr <- exprs(gset)

grp <- ifelse(grepl("long-term", pd$title, ignore.case=TRUE), "Long",
       ifelse(grepl("short-term", pd$title, ignore.case=TRUE), "Short", NA))
cat("  group counts:", paste(names(table(grp)), table(grp), collapse=" / "), "\n")

# 探针->基因：用 GPL10558.annot.gz（ID -> Gene symbol）
ann_gz <- file.path(root, "data/raw/GPL10558.annot.gz")
gene_sym <- rep(NA_character_, nrow(expr))
if (file.exists(ann_gz)) {
  ann <- fread(ann_gz, data.table=FALSE, check.names=FALSE, sep="\t",
               skip="!platform_table_begin", quote="")
  cat("  ann cols:", paste(head(names(ann),5), collapse=","), "\n")
  sym_col <- grep("^Gene symbol$", names(ann), value=TRUE)
  if (length(sym_col) > 0) {
    ids <- as.character(ann[[1]])
    sym <- as.character(ann[[sym_col[1]]])
    names(sym) <- ids
    gene_sym <- sym[rownames(expr)]
    gene_sym <- sapply(gene_sym, function(x) strsplit(as.character(x), " /// |///| // |;")[1][1])
    cat("  annotated probes:", sum(!is.na(gene_sym) & gene_sym!=""), "/", length(gene_sym), "\n")
  }
} else {
  cat("  WARNING: no annotation file; using probe IDs\n")
}

per_dat <- data.table(probe=rownames(expr), gene=as.character(gene_sym),
                      as.data.frame(expr), check.names=FALSE)
fwrite(per_dat, file.path(root, "data/proc/GSE125498_expr_raw.tsv"), sep="\t")
saveRDS(list(expr=expr, grp=grp, gene_sym=gene_sym),
        file.path(root, "data/proc/GSE125498_proc.rds"))
cat("  raw expr dims:", dim(expr), " saved.\n")

# ============ 2) 脑侧 GSE104687 ============
cat("\n=== Processing GSE104687 (brain) ===\n")
f2 <- file.path(root, "data/raw/GSE104687_series_matrix.txt.gz")
es2 <- getGEO(filename = f2, GSEMatrix = TRUE, getGPL = FALSE)
gset2 <- if (is.list(es2)) es2[[1]] else es2
pd2 <- pData(gset2)

ttl <- as.character(pd2$title)
tbi <- ifelse(grepl("NoTBI", ttl), "NoTBI", ifelse(grepl("TBI", ttl), "TBI", NA))
# brain region 在 characteristics_ch1 (第0个字段)
region <- sub("brain region: *", "", as.character(pd2$characteristics_ch1))
# 痴呆：NoDem_ 含 "Dem_"，须先排除
demo <- ifelse(grepl("NoDem", ttl), "NoDem", ifelse(grepl("Dem", ttl), "Dem", NA))
sex <- ifelse(grepl("_M_", ttl), "M", ifelse(grepl("_F_", ttl), "F", NA))
desc <- as.character(pd2$description)  # 数字ID

meta <- data.table(gsm=rownames(pd2), id=desc, tbi=tbi, region=region,
                   demo=demo, sex=sex, title=as.character(pd2$title))
cat("  TBI counts:", paste(names(table(tbi)), table(tbi), collapse=" / "), "\n")
cat("  regions:", paste(names(table(region)), table(region), collapse=" / "), "\n")
fwrite(meta, file.path(root, "data/proc/GSE104687_sample_meta.tsv"), sep="\t")

# FPKM 矩阵：首列表头为空字符串，作为行名
cat("  reading FPKM matrix (56M)...\n")
fpkm <- fread(file.path(root, "data/raw/GSE104687_TBT_normalized_FPKM.csv.gz"),
              data.table=FALSE, check.names=FALSE, header=TRUE)
cn <- names(fpkm)
cat("  first colnames:", head(cn,3), "\n")
rownames(fpkm) <- fpkm[[1]]
fpkm <- as.matrix(fpkm[, -1, drop=FALSE])
cat("  FPKM dims:", dim(fpkm), "\n")
cat("  FPKM col example:", head(colnames(fpkm),3), "\n")
cat("  matched IDs:", sum(colnames(fpkm) %in% meta$id), "/", ncol(fpkm), "\n")
saveRDS(list(fpkm=fpkm, meta=meta), file.path(root, "data/proc/GSE104687_proc.rds"))
cat("  saved.\n")
