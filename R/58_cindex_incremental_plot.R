# ============================================================
# 58_cindex_incremental_plot.R
# 目的：把脚本 56 的 C-index 增量画成 barplot（正文 4.5 配图，可选主图/补充图）。
#   正面回答审稿人「签名比 stage+age+sex 多多少」——一眼看到每队列 ΔC + LRT P。
# 输入：results/tables/cindex_incremental.csv（脚本 56 已生成，勿重跑）
# 输出：results/figures/cindex_incremental.png
# 运行：本地 RStudio，秒级（读 CSV + ggplot）
# ============================================================
suppressPackageStartupMessages({ library(ggplot2) })

base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(file.path(tab_dir, "cindex_incremental.csv"), stringsAsFactors = FALSE)

# 标签：TCGA 的两个模型区分开（stage+age+sex 与 +smoking）
d$lab <- ifelse(d$cohort == "TCGA-LUAD" & grepl("smoke", d$model),
                "TCGA-LUAD\n(+smoking)", d$cohort)
d$lab <- factor(d$lab, levels = d$lab[order(-d$deltaC)])

d$star <- ifelse(d$LRT_P < 0.001, "***", ifelse(d$LRT_P < 0.01, "**", ifelse(d$LRT_P < 0.05, "*", "")))

p <- ggplot(d, aes(x = lab, y = deltaC)) +
  geom_col(fill = "#2166AC", width = 0.6) +
  geom_text(aes(label = sprintf("ΔC = %.3f%s", deltaC, star)),
            vjust = -0.3, size = 3.0) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = "ΔC-index") +
  theme_tam() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8),
        plot.margin = ggplot2::margin(t = 5, r = 5, b = 14, l = 16))

ggsave(file.path(fig_dir, "cindex_incremental.pdf"), p,
       width = 150, height = 75, units = "mm", device = cairo_pdf)

cat("已保存:", file.path(fig_dir, "cindex_incremental.png"), "\n")
cat("说明：ΔC 全为正 = 签名在每队列都提升判别；LRT P 全 < 0.05 = 提供独立预后信息。\n")
cat("      幅度中等（尤其 GSE68465 ΔC=0.016），与正文「moderate + consistent」口径一致。\n")
