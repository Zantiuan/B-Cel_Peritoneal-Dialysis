suppressPackageStartupMessages({ library(limma); library(data.table) })
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
set.seed(42)

# ============ 腹膜 GSE125498: long vs short PD ============
cat("=== DEA peritoneum (Long vs Short PD) ===\n")
pe <- readRDS(file.path(root,"data/proc/GSE125498_proc.rds"))
expr <- pe$expr; grp <- pe$grp; gene_sym <- pe$gene_sym
# 背景校正+分位数标准化（Illumina 已导出，做 quantile 更稳）
expr_n <- normalizeBetweenArrays(expr, method="quantile")
design <- model.matrix(~ 0 + factor(grp))
colnames(design) <- c("Long","Short")
fit <- lmFit(expr_n, design)
contr <- makeContrasts(Long-Short, levels=design)
fit2 <- contrasts.fit(fit, contr); fit2 <- eBayes(fit2)
res <- topTable(fit2, number=Inf, coef=1, sort.by="P")
de_per <- data.table(gene=as.character(gene_sym[rownames(res)]),
                     probe=rownames(res), logFC=res$logFC,
                     adjP=res$adj.P.Val, P=res$P.Value, aveExpr=res$AveExpr)
de_per <- de_per[!is.na(gene) & gene!=""]
fwrite(de_per, file.path(root,"results/DEA_peritoneum_longVSshort.tsv"), sep="\t")
sig_per <- de_per[adjP<0.05 & abs(logFC)>0.5]
cat("  sig DEGs (adjP<0.05 & |logFC|>0.5):", nrow(sig_per), "\n")
cat("  top up:", paste(head(sig_per[order(-logFC),gene],8), collapse=","), "\n")
cat("  top down:", paste(head(sig_per[order(logFC),gene],8), collapse=","), "\n")

# ============ 脑 GSE104687: TBI vs NoTBI (FWM 主分析) ============
cat("\n=== DEA brain (TBI vs NoTBI, FWM) ===\n")
br <- readRDS(file.path(root,"data/proc/GSE104687_proc.rds"))
fpkm <- br$fpkm; meta <- br$meta
# log2 转换
lg <- log2(fpkm + 1)
meta <- as.data.frame(meta)

de_brain_list <- list()
for (reg in c("FWM","TCx","PCx","HIP")) {
  idx <- which(meta$region==reg)
  e <- lg[, idx, drop=FALSE]
  m <- meta[idx, , drop=FALSE]
  # 去除 FPKM 全为0的基因
  keep <- rowSums(e > 0.1) >= 5
  e <- e[keep, , drop=FALSE]
  # 设计: TBI + Dem + Sex (年龄信息在 title 里较难数值化，先用可用的协变量)
  tbi_f <- factor(m$tbi, levels=c("NoTBI","TBI"))
  dem_f <- factor(m$demo, levels=c("NoDem","Dem"))
  sex_f <- factor(m$sex)
  design <- model.matrix(~ tbi_f + dem_f + sex_f)
  fit <- lmFit(e, design)
  fit <- eBayes(fit)
  coef <- grep("tbi_fTBI", colnames(design))
  res <- topTable(fit, number=Inf, coef=coef, sort.by="P")
  deb <- data.table(gene=rownames(res), logFC=res$logFC, adjP=res$adj.P.Val,
                    P=res$P.Value, aveExpr=res$AveExpr, region=reg)
  de_brain_list[[reg]] <- deb
  sig <- deb[adjP<0.05 & abs(logFC)>0.3]
  cat(" ", reg, ": n=", nrow(deb), " sig(adjP<.05,|logFC|>.3)=", nrow(sig), "\n", sep="")
}
de_brain <- rbindlist(de_brain_list)
fwrite(de_brain, file.path(root,"results/DEA_brain_allregions.tsv"), sep="\t")

# FWM 主结果单独存
de_fwm <- de_brain[region=="FWM"]
sig_fwm <- de_fwm[adjP<0.05 & abs(logFC)>0.3]
cat("  FWM top up:", paste(head(sig_fwm[order(-logFC),gene],8), collapse=","), "\n")
cat("  FWM top down:", paste(head(sig_fwm[order(logFC),gene],8), collapse=","), "\n")

saveRDS(list(per=de_per, brain=de_brain), file.path(root,"data/proc/dea_results.rds"))
