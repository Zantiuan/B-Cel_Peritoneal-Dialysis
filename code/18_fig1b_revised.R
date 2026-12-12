# 18_fig1b_revised.R
# Regenerate the labeled volcano (fig1b) for the revised manuscript.
# Label set follows the revised hub-gene list (B-cell/adaptive-immunity axis);
# AQP1 (old water-channel narrative) is no longer annotated.

suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

root <- "E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo"
fig <- file.path(root, "figures")

per <- fread(file.path(root, "results/DEA_peritoneum_longVSshort.tsv"))
per <- per[!is.na(gene) & gene != "" & gene != "character(0)"]
per[, sig := ifelse(adjP < 0.05 & abs(logFC) > 0.5,
             ifelse(logFC > 0, "Up", "Down"), "NS")]

# annotate labels BEFORE building the ggplot (ggplot snapshots data at build time)
hub <- c("CD79A", "CD24", "BLK", "CCR7", "CXCR5", "CD40LG")
per$label <- ifelse(per$gene %in% hub, per$gene, "")

p1 <- ggplot(per, aes(x = logFC, y = -log10(P + 1e-300), color = sig)) +
  geom_point(size = 1, alpha = 0.7) +
  scale_color_manual(values = c(Up = "#d62728", Down = "#1f77b4", NS = "grey80")) +
  theme_bw() + labs(title = "Peritoneum: Long- vs Short-term PD",
                    subtitle = "Red=up, Blue=down in long-term PD",
                    x = "log2 FC", y = "-log10 P") +
  theme(legend.title = element_blank())

p1b <- p1 + geom_text(aes(label = label), size = 3, vjust = -1, color = "black")
ggsave(file.path(fig, "fig1b_volcano_labeled.png"), p1b, width = 7.5, height = 5, dpi = 150)
cat("Saved figures/fig1b_volcano_labeled.png\n")
