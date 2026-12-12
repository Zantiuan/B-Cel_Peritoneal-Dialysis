suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(igraph); library(ggraph) })
root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
fig <- file.path(root,"figures"); dir.create(fig, showWarnings=FALSE)
set.seed(42)

# 1) 腹膜 DEG 火山图
per <- fread(file.path(root,"results/DEA_peritoneum_longVSshort.tsv"))
per <- per[!is.na(gene)&gene!=""&gene!="character(0)"]
per[, sig := ifelse(adjP<0.05 & abs(logFC)>0.5,
             ifelse(logFC>0,"Up","Down"),"NS")]
p1 <- ggplot(per, aes(x=logFC, y=-log10(P+1e-300), color=sig)) +
  geom_point(size=1, alpha=0.7) +
  scale_color_manual(values=c(Up="#d62728",Down="#1f77b4",NS="grey80")) +
  theme_bw() + labs(title="Peritoneum: Long- vs Short-term PD",
                    subtitle="Red=up, Blue=down in long-term PD", x="log2 FC", y="-log10 P") +
  theme(legend.title=element_blank())
ggsave(file.path(fig,"fig1_volcano_peritoneum.png"), p1, width=7,height=5,dpi=150)

# 标注 hub 基因
hub <- c("CD79A","CD24","BLK","CCR7","CXCR5","CD40LG","AQP1")
per$label <- ifelse(per$gene %in% hub, per$gene, "")
p1b <- p1 + geom_text(aes(label=label), size=3, vjust=-1, color="black")
ggsave(file.path(fig,"fig1b_volcano_labeled.png"), p1b, width=7.5,height=5,dpi=150)

# 2) PPI 网络（hub 着色）
if (file.exists(file.path(root,"data/proc/ppi_graph.rds"))) {
  g <- readRDS(file.path(root,"data/proc/ppi_graph.rds"))
  deg <- degree(g)
  V(g)$deg <- deg[V(g)$name]
  V(g)$hub <- ifelse(V(g)$name %in% hub, "hub", "other")
  p2 <- ggraph(g, layout="fr") + geom_edge_link(alpha=0.3, colour="grey60") +
    geom_node_point(aes(size=deg, color=hub)) +
    scale_color_manual(values=c(hub="#d62728",other="grey50")) +
    theme_void() + labs(title="PPI network: peritoneum DEGs (STRING)")
  ggsave(file.path(fig,"fig2_ppi_network.png"), p2, width=7,height=6,dpi=150)
}

# 3) GSEA 图（如有）
if (file.exists(file.path(root,"data/proc/gsea_res.rds"))) {
  gr <- readRDS(file.path(root,"data/proc/gsea_res.rds"))
  for (nm in names(gr)) {
    r <- gr[[nm]]
    p3 <- ggplot(r, aes(x=1:nrow(r), y=NES)) + geom_col(aes(fill=NES>0)) +
      coord_flip() + theme_bw() +
      labs(title=paste0("GSEA: peritoneum ",nm," set in TBI brain"),
           x="", y="NES") + theme(legend.position="none")
    ggsave(file.path(fig,paste0("fig3_gsea_",nm,".png")), p3, width=5,height=3,dpi=150)
  }
}

# 4) 免疫浸润箱线图（TBI vs NoTBI 差异前6）
if (file.exists(file.path(root,"results/CIBERSORT_fractions.tsv"))) {
  fr <- fread(file.path(root,"results/CIBERSORT_fractions.tsv"))
  ctres <- fread(file.path(root,"results/CIBERSORT_TBI_vs_NoTBI.tsv"))
  top <- head(ctres$cell_type,6)
  frsub <- fr[, c("tbi", top), with=FALSE]
  frl <- melt(frsub, id.vars="tbi", variable.name="cell_type", value.name="fraction")
  frl <- frl[!is.na(tbi)]
  p4 <- ggplot(frl, aes(x=tbi, y=fraction, fill=tbi)) +
    geom_boxplot(alpha=0.7) + facet_wrap(~cell_type, scales="free_y") +
    scale_fill_manual(values=c(NoTBI="#1f77b4",TBI="#d62728")) +
    theme_bw() + labs(title="Immune infiltration: TBI vs NoTBI (brain FWM)") +
    theme(legend.position="none", axis.text.x=element_text(angle=45,hjust=1))
  ggsave(file.path(fig,"fig4_immune_infiltration.png"), p4, width=9,height=6,dpi=150)
}

# 5) 单细胞 marker 表达热图（腹膜）
if (file.exists(file.path(root,"results/scRNA_peritoneum_cluster_expression.tsv"))) {
  sc <- fread(file.path(root,"results/scRNA_peritoneum_cluster_expression.tsv"))
  m <- as.matrix(sc[, -1]); rownames(m) <- sc$cluster
  # 缩放
  ms <- t(scale(t(m)))
  df <- as.data.frame(as.table(ms)); names(df) <- c("cluster","gene","expr")
  p5 <- ggplot(df, aes(x=gene, y=cluster, fill=expr)) + geom_tile() +
    scale_fill_gradient2(low="#1f77b4",mid="white",high="#d62728") +
    theme_bw() + labs(title="Peritoneum scRNA: hub gene expression by cluster") +
    theme(axis.text.x=element_text(angle=45,hjust=1))
  ggsave(file.path(fig,"fig5_scrna_peritoneum.png"), p5, width=7,height=5,dpi=150)
}

cat("Figures saved to:", fig, "\n")
cat(paste(list.files(fig),collapse="\n"),"\n")
