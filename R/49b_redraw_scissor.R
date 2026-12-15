# ============================================================
# 49b_redraw_scissor.R —— 读 scissor_enrichment.csv，秒级重画 Scissor 富集图
# 不重跑 Scissor（大对象 + 计算慢），结果早存 CSV
# ============================================================
suppressPackageStartupMessages({ library(ggplot2) })
source(file.path("R", "theme_tam.R"))

base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")

res <- read.csv(file.path(tab_dir, "scissor_enrichment.csv"), stringsAsFactors = FALSE)
cat("CSV 列名:", paste(colnames(res), collapse = ", "), "\n")

# 只用 NMF program 部分（不含 Mφ subtype）
if ("var" %in% colnames(res)) res <- res[res$var == "NMF program", ]
plot_df <- res
# 按 CSV 实际名字（Program_N）的数字序排序，勿用字典序
g <- unique(plot_df$group)
g_num <- suppressWarnings(as.numeric(sub("Program_", "", g)))
plot_df$group <- factor(plot_df$group, levels = g[order(g_num)])
cat("X 轴程序顺序:", paste(levels(plot_df$group), collapse = ", "), "\n")
plot_df$sig   <- ifelse(plot_df$P < 0.05, "P<0.05", "ns")

wilson_ci <- function(k, n) {
  z <- qnorm(0.975); p <- k / n; d <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / d
  half   <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(lo = center - half, hi = center + half)
}
ciw <- t(mapply(wilson_ci, plot_df$n_pos, plot_df$n_total))
plot_df$lo <- ciw[, "lo"]; plot_df$hi <- ciw[, "hi"]
overall_pos <- round(sum(plot_df$n_pos) / sum(plot_df$n_total), 3)

plot_df$star <- ifelse(plot_df$P < 0.001, "***", ifelse(plot_df$P < 0.01, "**", ifelse(plot_df$P < 0.05, "*", "")))
# 双色：富集（>overall）红 = 不良预后；缺失（<overall）蓝 = 良好预后
plot_df$direction <- ifelse(plot_df$pos_frac > overall_pos, "Enriched", "Depleted")

p <- ggplot(plot_df, aes(x = group, y = pos_frac, fill = direction)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, linewidth = 0.35, color = "grey55") +
  geom_hline(yintercept = overall_pos, linetype = 2, color = "grey45") +
  geom_text(aes(y = hi, label = star), vjust = -0.3, size = 3.5) +
  scale_fill_manual(values = c("Enriched" = "#C0392B", "Depleted" = "#2980B9")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  scale_x_discrete(labels = function(x) sub("Program_", "P", x)) +
  labs(x = NULL, y = "Scissor+ fraction") +
  theme_tam() +
  theme(legend.position = "none")
ggsave(file.path(fig_dir, "scissor_enrichment.pdf"), p, width = 110, height = 60, units = "mm", device = cairo_pdf)
cat("图注：虚线 = 总体 Scissor+ 比例", overall_pos, "；P2 无显著富集结果未显示。\n")
cat("已保存 scissor_enrichment.pdf（虚线 = 总体 Scissor+ 比例", overall_pos, "）\n")
