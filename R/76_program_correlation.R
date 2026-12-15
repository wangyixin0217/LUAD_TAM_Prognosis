# ============================================================
# 76_program_correlation.R
# 目的：程序间相关（Pearson）热图 —— 解释 LASSO 为何「空模型/选子集」
#       9 程序（P2-P10）在 TCGA 训练集的打分高度共线 → LASSO 只保留条件贡献
#       最大的程序，共线伙伴被吸收（对应正文 4.2 节「空模型」的解释）
# 输入：validation_cohorts/bulk_program_scores.rds（TCGA-LUAD 的 9 程序打分）
# 输出：results/figures/program_correlation_heatmap.png
# 依赖：ggplot2
# 运行：本地 RStudio（秒级）
# ============================================================

suppressPackageStartupMessages({ library(ggplot2) })

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
fig_dir <- file.path(base, "results", "figures")
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

d <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))
S <- as.matrix(d$scores[["TCGA-LUAD"]])

progs <- colnames(S)[order(as.integer(sub("P", "", colnames(S))))]   # 数字序 P2..P10
S <- S[, progs, drop = FALSE]

C <- cor(S, method = "pearson")
cat("程序 × 程序 Pearson 相关矩阵（TCGA-LUAD）:\n")
print(round(C, 2))

long <- expand.grid(row = rownames(C), col = colnames(C), stringsAsFactors = FALSE)
long$r   <- as.vector(C)
long$row <- factor(long$row, levels = progs)
long$col <- factor(long$col, levels = progs)
long$txtcol <- ifelse(long$r > 0.85, "white", "black")   # 深色格子白字

gg <- ggplot(long, aes(col, row, fill = r)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", r), color = txtcol), size = 2.8) +
  scale_color_identity() +
  scale_fill_gradient(low = "#F7F7F7", high = "#B2182B",
                      limits = c(min(long$r), 1), name = "Pearson r") +
  scale_y_discrete(limits = rev(progs)) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_tam() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())

ggsave(file.path(fig_dir, "program_correlation_heatmap.pdf"), gg,
       width = 180, height = 158, units = "mm", device = cairo_pdf, bg = "white")
cat("已保存 program_correlation_heatmap.png\n")
