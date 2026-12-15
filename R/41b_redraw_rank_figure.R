# ============================================================
# 41b_redraw_rank_figure.R
# 读 nmf_rank_survey.csv，用 ggplot2 重画 NMF 稳定性图（不重跑 NMF，秒级）
# 目的：替代 41 的 base R plot(est)，统一 theme_tam 极简风
# 运行：本地 RStudio（只读 CSV + 画图，几秒）
# ============================================================
suppressPackageStartupMessages({ library(ggplot2) })
source(file.path("R", "theme_tam.R"))

OUT_TAB <- file.path(".", "results", "tables")
OUT_FIG <- file.path(".", "results", "figures")

s <- read.csv(file.path(OUT_TAB, "nmf_rank_survey.csv"), check.names = FALSE)
cat("CSV 列名:", paste(colnames(s), collapse = ", "), "\n")

# 动态匹配列名（不同 NMF 版本列名可能略异）
col_coph <- grep("cophenetic", colnames(s), value = TRUE)[1]
col_disp <- grep("dispersion", colnames(s), value = TRUE)[1]
col_sil  <- grep("silhouette", colnames(s), value = TRUE)[1]
col_rank <- grep("rank", colnames(s), value = TRUE)[1]
k_vec <- s[[col_rank]]

s_long <- data.frame(
  k = rep(k_vec, 3),
  metric = factor(rep(c("Cophenetic", "Dispersion", "Silhouette"), each = length(k_vec)),
                  levels = c("Cophenetic", "Dispersion", "Silhouette")),
  value = c(s[[col_coph]], s[[col_disp]], s[[col_sil]])
)

g <- ggplot(s_long, aes(k, value, color = metric)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.5) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c(Cophenetic = "#2166AC", Dispersion = "#B2182B", Silhouette = "#1B9E77"),
                     guide = "none") +
  labs(x = "Number of programs (k)", y = NULL) +
  theme_tam() +
  theme(strip.background = element_rect(fill = "grey92", color = NA),
        strip.text = element_text(size = 8, margin = ggplot2::margin(t = 2, b = 2)))
ggsave(file.path(OUT_FIG, "nmf_rank_survey.pdf"), g, width = 120, height = 150, units = "mm", device = cairo_pdf)
cat("已保存 nmf_rank_survey.pdf\n")
