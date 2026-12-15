# ============================================================
# 68_axis_barplot_final.R
# 最终版：三轴配受体对差异 barplot
# 修复：黑背景（theme_minimal 透明背景 → 强制白底 + ggsave bg="white"）
# 微调：色盲友好配色(#E64B35红/#4DBBD5蓝) + 英文标签 + 黑边 + 大字号
# 运行：云端 RStudio（加载 cellchat_results.rds，秒级）
# 输出：cellchat/axis_prob_diff_barplot_final.png
# ============================================================

suppressPackageStartupMessages({ library(CellChat); library(ggplot2); library(data.table) })
DIS <- file.path(".", "discovery")
out_dir <- file.path(DIS, "cellchat")

res <- readRDS(file.path(out_dir, "cellchat_results.rds"))
cc_nompr <- res$nonMPR; cc_mpr <- res$MPR_pCR

axis_ligands <- c("SPP1","CXCL9","CXCL10","CXCL11","CXCL13","LGALS9")

df_n <- subsetCommunication(cc_nompr); df_n$group <- "nonMPR"
df_m <- subsetCommunication(cc_mpr);   df_m$group <- "MPR_pCR"
df <- rbind(df_n, df_m)

df_axis <- df[df$ligand %in% axis_ligands, ]
df_axis$prob <- as.numeric(df_axis$prob)

# 配体-受体对级别，两组 prob 总和，diff = nonMPR - MPR_pCR
agg <- aggregate(prob ~ ligand + receptor + group, df_axis, FUN = sum)
wide <- dcast(as.data.table(agg), ligand + receptor ~ group, value.var = "prob", fill = 0)
wide$diff <- wide$nonMPR - wide$MPR_pCR
setorder(wide, -diff)
wide <- head(wide, 15)

wide$pair <- paste0(wide$ligand, " → ", gsub("_", "-", wide$receptor))
wide$pair <- factor(wide$pair, levels = rev(wide$pair))
wide$dir <- ifelse(wide$diff > 0, "Enriched in nonMPR", "Enriched in MPR_pCR")

lim <- max(abs(wide$diff), na.rm = TRUE)
lim_round <- ceiling(lim)   # 向上取整：3.923 → 4，让图例标注到整数（避免 -4/4 被 limits 裁剪）
gg <- ggplot(wide, aes(x = pair, y = diff, fill = diff)) +
  geom_col(color = "grey85", linewidth = 0.25, width = 0.75) +
  coord_flip() +
  scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35",
                       midpoint = 0, limits = c(-lim_round, lim_round), name = NULL,
                       breaks = seq(-lim_round, lim_round, by = 2)) +
  geom_hline(yintercept = 0, color = "grey45", linetype = "dashed", linewidth = 0.4) +
  labs(x = NULL, y = "Δ Communication Probability (nonMPR − MPR_pCR)", fill = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    axis.line  = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black"),
    axis.text  = element_text(color = "black", size = 12),
    axis.text.y = element_text(size = 11),
    axis.title = element_text(face = "bold"),
    legend.position = "top",
    legend.justification = "center",
    legend.key.width = unit(1.5, "cm"),
    legend.key.height = unit(0.4, "cm"),
    legend.text = element_text(size = 11)
  )

ggsave(file.path(out_dir, "axis_prob_diff_barplot_final.pdf"), gg,
       width = 180, height = 120, units = "mm", device = cairo_pdf, bg = "white")
cat("已保存 axis_prob_diff_barplot_final.png\n")
