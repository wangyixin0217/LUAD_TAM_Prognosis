# ============================================================
# 44b_redraw_drug_figure.R —— 读已存 pred_drug 预测矩阵，秒级重画药敏图
# 前提：44 跑完后已执行 saveRDS(pred_drug, .../results/rds/drug_predicted_ic50.rds)
# 关键：IC50 log10 后做 Z-score（每药标准化到均值 0，跨药可比 + 组间差异清晰）；
#       取 8 个唯一药（去重，凑对称 4×2）；标 P 星号
# ============================================================
suppressPackageStartupMessages({ library(ggplot2) })
source(file.path("R", "theme_tam.R"))

base    <- "."
res_dir <- file.path(base, "results")
tab_dir <- file.path(res_dir, "tables")
fig_dir <- file.path(res_dir, "figures")

pred_drug <- readRDS(file.path(res_dir, "rds", "drug_predicted_ic50.rds"))
res       <- read.csv(file.path(tab_dir, "drug_sensitivity_by_risk.csv"), stringsAsFactors = FALSE)
sig       <- readRDS(file.path(res_dir, "rds", "signature_results.rds"))
risk      <- sig$risk[["TCGA-LUAD"]]

common <- intersect(rownames(pred_drug), names(risk))
pred_drug <- pred_drug[common, , drop = FALSE]
risk <- risk[common]
grp <- factor(ifelse(risk > median(risk), "High", "Low"), levels = c("Low", "High"))

clean_name <- function(x) sub("_\\d+$", "", x)
res$clean <- clean_name(res$drug)
res_unique <- res[!duplicated(res$clean), ]   # 同药两条目保留 P 最小的一条
top8 <- head(res_unique, 8)                   # 前 8 个唯一药

long <- do.call(rbind, lapply(seq_len(nrow(top8)), function(i) {
  d <- top8$drug[i]
  v <- log10(as.numeric(pred_drug[, d]))
  z <- (v - mean(v)) / sd(v)                  # 每药内 Z-score
  data.frame(drug = top8$clean[i], zscore = z, group = grp)
}))
long$drug <- factor(long$drug, levels = top8$clean)

star <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
ann <- data.frame(drug = factor(top8$clean, levels = top8$clean),
                  label = star(top8$padj))

p <- ggplot(long, aes(x = group, y = zscore, fill = group)) +
  geom_boxplot(width = 0.4, outlier.shape = NA, alpha = 0.85) +
  geom_text(data = ann, aes(x = 1.5, y = Inf, label = label),
            inherit.aes = FALSE, vjust = 1.3, size = 3.2) +
  facet_wrap(~ drug, ncol = 4) +
  scale_fill_manual(values = c("Low" = "#2980B9", "High" = "#C0392B")) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  labs(x = NULL, y = "Predicted IC50 (log10, Z-score)") +
  theme_tam() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text = element_text(size = 8, margin = ggplot2::margin(t = 2, b = 2)))
ggsave(file.path(fig_dir, "drug_sensitivity_by_risk.pdf"), p,
       width = 180, height = 75, units = "mm", device = cairo_pdf)
cat("已保存 drug_sensitivity_by_risk.pdf（IC50 log10 Z-score；8 个唯一药；星号 = BH padj）\n")
