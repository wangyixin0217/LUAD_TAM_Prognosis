# ============================================================
# 51b_redraw_subtype.R —— 读已存 CSV/RDS，秒级重画 51 的两张图（不重算数据）
# 前提：51 跑过一次，已存 macrophage_subtype_by_risk.csv + macrophage_subtype_long.rds
# ============================================================
suppressPackageStartupMessages({ library(ggplot2) })
source(file.path("R", "theme_tam.R"))

base    <- "."
res_dir <- file.path(base, "results")
tab_dir <- file.path(res_dir, "tables")
fig_dir <- file.path(res_dir, "figures")
rds_dir <- file.path(res_dir, "rds")

res     <- read.csv(file.path(tab_dir, "macrophage_subtype_by_risk.csv"), stringsAsFactors = FALSE)
long_df <- readRDS(file.path(rds_dir, "macrophage_subtype_long.rds"))
cat("res 列名:", paste(colnames(res), collapse = ", "), "\n")

# ============ p1 热图 ============
res$sig <- ifelse(res$padj < 0.001, "***", ifelse(res$padj < 0.01, "**",
            ifelse(res$padj < 0.05, "*", "")))
res$txt_color <- ifelse(abs(res$diff) > 0.1, "white", "black")
p1 <- ggplot(res, aes(x = cohort, y = subtype, fill = diff)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sig, color = txt_color), size = 3.5) +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, name = "High-Low\nmedian diff") +
  labs(x = NULL, y = NULL) +
  theme_tam() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.margin = ggplot2::margin(l = 8))
ggsave(file.path(fig_dir, "macrophage_subtype_heatmap.pdf"), p1, width = 90, height = 90, units = "mm", device = cairo_pdf)

# ============ p2 箱线图 ============
pvals <- do.call(rbind, lapply(split(long_df, interaction(long_df$subtype, long_df$cohort)), function(x) {
  if (length(unique(x$group)) < 2 || any(table(x$group) < 2)) {
    return(data.frame(subtype = x$subtype[1], cohort = x$cohort[1], P = NA_real_))
  }
  data.frame(subtype = x$subtype[1], cohort = x$cohort[1],
             P = wilcox.test(value ~ group, data = x)$p.value)
}))
pvals$padj <- p.adjust(pvals$P, "BH")
star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns"))))
pvals$label <- star(pvals$padj)

for (s in unique(long_df$subtype)) {
  idx <- long_df$subtype == s
  long_df$value[idx] <- (long_df$value[idx] - mean(long_df$value[idx])) / sd(long_df$value[idx])
}
levels(long_df$subtype) <- sub("^Mφ_", "", levels(long_df$subtype))
pvals$subtype <- factor(sub("^Mφ_", "", as.character(pvals$subtype)), levels = levels(long_df$subtype))

# 点图 + 误差线：每 subtype × cohort × group 的均值 ± SEM
summ <- do.call(rbind, lapply(split(long_df, interaction(long_df$subtype, long_df$cohort, long_df$group)), function(x) {
  data.frame(subtype = x$subtype[1], cohort = x$cohort[1], group = x$group[1],
             mean = mean(x$value), se = sd(x$value) / sqrt(nrow(x)))
}))
summ$subtype <- factor(summ$subtype, levels = levels(long_df$subtype))
summ$cohort  <- factor(summ$cohort,  levels = levels(long_df$cohort))

# 星号 y 位置 = 每个 subtype × cohort 的 max(mean + se)，标在点正上方
star_pos <- aggregate(mean + se ~ subtype + cohort, data = summ, FUN = max)
names(star_pos)[3] <- "y_max"
pvals <- merge(pvals, star_pos, by = c("subtype", "cohort"), all.x = TRUE)

p2 <- ggplot(summ, aes(x = cohort, y = mean, color = group, group = group)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey45") +
  geom_point(size = 1.8, position = position_dodge(0.5)) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2,
                linewidth = 0.5, position = position_dodge(0.5), show.legend = FALSE) +
  geom_text(data = pvals, aes(x = cohort, y = Inf, label = label),
            inherit.aes = FALSE, vjust = 1.6, size = 2.8) +
  facet_wrap(~ subtype, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c("Low" = "#2980B9", "High" = "#C0392B")) +
  scale_y_continuous(breaks = function(x) pretty(x, n = 3),
                     expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = NULL, y = "Subtype signature (Z-score)") +
  theme_tam() +
  theme(legend.position = "bottom",
        legend.background = element_blank(),
        legend.key = element_blank(),
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text = element_text(size = 8, hjust = 0, margin = ggplot2::margin(t = 1, b = 1)),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 0.5))
ggsave(file.path(fig_dir, "macrophage_subtype_key_boxplot.pdf"), p2, width = 110, height = 140, units = "mm", device = cairo_pdf)
cat("图注：蓝色 = Low risk，红色 = High risk；点 = 均值，误差线 = SEM。\n")
cat("已保存 heatmap + key_boxplot 两图\n")
