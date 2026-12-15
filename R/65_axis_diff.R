# ============================================================
# 65_axis_diff.R
# 三轴（SPP1 / CXCL / LGALS9-TIM3）在 nonMPR vs MPR_pCR 的通讯概率对比
# 运行：云端 RStudio（加载已存 cellchat_results.rds，秒级）
# 输出：cellchat/axis_prob_comparison.csv + axis_prob_diff_barplot.png
# ============================================================

suppressPackageStartupMessages({ library(CellChat); library(ggplot2); library(data.table) })
DIS <- file.path(".", "discovery")
out_dir <- file.path(DIS, "cellchat")

res <- readRDS(file.path(out_dir, "cellchat_results.rds"))
cc_nompr <- res$nonMPR; cc_mpr <- res$MPR_pCR

df_n <- subsetCommunication(cc_nompr); df_n$group <- "nonMPR"
df_m <- subsetCommunication(cc_mpr);   df_m$group <- "MPR_pCR"
df <- rbind(df_n, df_m)

# 探测通讯概率列名
prob_col <- intersect(c("prob", "probability"), colnames(df))
if (length(prob_col) == 0) { cat("df 列名:\n"); print(colnames(df)); stop("未找到 prob 列") }
prob_col <- prob_col[1]
cat("通讯概率列:", prob_col, "\n")

# 三轴配体
axis_ligands <- c("SPP1", "CXCL9", "CXCL10", "CXCL11", "CXCL13", "LGALS9")
df_axis <- df[df$ligand %in% axis_ligands, ]
df_axis[[prob_col]] <- as.numeric(df_axis[[prob_col]])

# 按 (ligand, receptor, group) 汇总 prob
agg <- aggregate(df_axis[[prob_col]],
                 by = list(ligand = df_axis$ligand, receptor = df_axis$receptor, group = df_axis$group),
                 FUN = sum)
names(agg)[4] <- "prob_sum"

# 宽表：nonMPR vs MPR_pCR
wide <- dcast(as.data.table(agg), ligand + receptor ~ group, value.var = "prob_sum", fill = 0)
wide$diff  <- wide$nonMPR - wide$MPR_pCR
wide$log2ratio <- log2((wide$nonMPR + 1e-6) / (wide$MPR_pCR + 1e-6))
setorder(wide, -diff)
write.csv(wide, file.path(out_dir, "axis_prob_comparison.csv"), row.names = FALSE)

cat("\n===== 三轴配受体对：通讯概率 nonMPR vs MPR_pCR（diff = nonMPR − MPR）=====\n")
print(as.data.frame(wide), digits = 3)

# barplot：diff 最大的 top 15（红=nonMPR 增强，蓝=MPR 增强）
top <- head(wide, 15)
top$pair <- paste0(top$ligand, " → ", top$receptor)
top$pair <- factor(top$pair, levels = rev(top$pair))
top$dir <- ifelse(top$diff > 0, "nonMPR 增强", "MPR_pCR 增强")

gg <- ggplot(top, aes(x = pair, y = diff, fill = dir)) +
  geom_col(color = "black", linewidth = 0.3, width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c("nonMPR 增强" = "#C0392B", "MPR_pCR 增强" = "#2E86AB")) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  labs(x = NULL, y = "Δ 通讯概率 (nonMPR − MPR_pCR)", fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(color = "black", linewidth = 0.4),
        axis.ticks = element_line(color = "black"),
        legend.position = "top")

ggsave(file.path(out_dir, "axis_prob_diff_barplot.pdf"), gg, width = 180, height = 120, units = "mm", device = cairo_pdf)
cat("\n已保存 axis_prob_comparison.csv / axis_prob_diff_barplot.png\n")
