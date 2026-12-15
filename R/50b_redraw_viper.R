# ============================================================
# 50b_redraw_viper.R —— 读 viper_p8_tf_activity.csv，秒级重画 VIPER TF 条形图
# 不重跑 VIPER（regulon 推断慢），结果早存 CSV
# ============================================================
suppressPackageStartupMessages({ library(ggplot2) })
source(file.path("R", "theme_tam.R"))

base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")

res <- read.csv(file.path(tab_dir, "viper_p8_tf_activity.csv"), stringsAsFactors = FALSE)
cat("CSV 列名:", paste(colnames(res), collapse = ", "), "\n")
res <- res[order(res$diff, decreasing = TRUE), ]   # 降序：diff 最大 = up

n_show <- 20
top <- head(res, n_show); bot <- tail(res, n_show)
plot_df <- rbind(
  data.frame(top, direction = "up"),      # top = diff 最大 = P8 上调
  data.frame(bot, direction = "down")     # bot = diff 最小 = P8 下调
)
plot_df <- plot_df[order(plot_df$diff), ]
plot_df$TF <- factor(plot_df$TF, levels = plot_df$TF)
plot_df$direction <- factor(plot_df$direction, levels = c("up", "down"))

p <- ggplot(plot_df, aes(x = TF, y = diff, fill = direction)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, color = "grey45", linewidth = 1.0) +
  coord_flip() +
  scale_fill_manual(values = c("up" = "#D7191C", "down" = "#2C7BB6"),
                    labels = c("up" = "P8 up", "down" = "P8 down"), name = NULL) +
  labs(x = NULL, y = "TF activity difference (P8 - non-P8)") +
  theme_tam() +
  theme(legend.position = "top",
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.margin = ggplot2::margin(b = 0),
        plot.margin = ggplot2::margin(t = 3, r = 5, b = 5, l = 9),
        axis.text.y = element_text(size = 8, face = "bold"))
ggsave(file.path(fig_dir, "viper_p8_tf_barplot.pdf"), p, width = 96, height = 114, units = "mm", device = cairo_pdf)
cat("图注：红色 = P8 上调 TF（diff>0），蓝色 = P8 下调 TF（diff<0）。\n")
cat("已保存 viper_p8_tf_barplot.pdf\n")
