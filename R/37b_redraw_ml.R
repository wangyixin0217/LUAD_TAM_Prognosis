# ============================================================
# 37b_redraw_ml.R —— 读 ml_combination_cindex.csv，秒级重画 ML 比较图
# 不重跑 RSF/XGBoost（提升树慢），C-index 结果早存 CSV
# ============================================================
suppressPackageStartupMessages({ library(ggplot2) })
source(file.path("R", "theme_tam.R"))

base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")

wide <- read.csv(file.path(tab_dir, "ml_combination_cindex.csv"), stringsAsFactors = FALSE, check.names = FALSE)
cat("CSV 列名:", paste(colnames(wide), collapse = ", "), "\n")
methods <- setdiff(colnames(wide), "cohort")

long <- do.call(rbind, lapply(methods, function(m) {
  data.frame(cohort = wide$cohort, method = m, Cindex = wide[[m]], stringsAsFactors = FALSE)
}))
long$cohort <- factor(long$cohort, levels = unique(long$cohort))
long$method <- factor(long$method, levels = methods)
long$lab <- sprintf("%.3f", long$Cindex)

p <- ggplot(long, aes(method, Cindex, fill = method)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = lab), vjust = -0.4, size = 3.0) +
  geom_hline(yintercept = 0.5, linetype = 2, color = "grey50") +
  facet_wrap(~ cohort, ncol = 1) +
  scale_fill_manual(values = c(LASSO = "#C0392B", RSF = "#1B9E77", XGBoost = "#2980B9")) +
  labs(x = NULL, y = "Harrell's C-index") +
  coord_cartesian(ylim = c(0.4, 1.05)) +
  theme_tam() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text = element_text(size = 8, margin = ggplot2::margin(t = 2, b = 2)))
ggsave(file.path(fig_dir, "ml_combination_cindex.pdf"), p, width = 90, height = 130, units = "mm", device = cairo_pdf)
cat("已保存 ml_combination_cindex.pdf\n")
