# ============================================================
# 22_km_curves.R
# 目的：4 个队列的 KM 生存曲线（高/低风险组），标注 log-rank P 和 HR(95%CI)
# 依赖：survival / survminer（若报"没有 survminer"，install.packages("survminer")）
# 运行：本地 RStudio（依赖 21 脚本输出的 signature_results.rds）
# ============================================================

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
})

base    <- "."
res_dir <- file.path(base, "results")
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
fig_dir <- file.path(res_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

sig <- readRDS(file.path(res_dir, "rds", "signature_results.rds"))
d   <- readRDS(file.path(base, "validation_cohorts", "bulk_program_scores.rds"))
surv <- d$surv
risk <- sig$risk            # list: cohort -> 命名风险分向量

cohorts <- names(risk)
plot_list <- list()

for (i in seq_along(cohorts)) {
  g <- cohorts[i]
  r <- risk[[g]]
  s <- surv[[g]]
  common <- intersect(names(r), rownames(s))
  df <- data.frame(
    time  = s[common, "time"] / 365.25,          # 天 → 年
    event = s[common, "event"],
    risk  = r[common]
  )
  df <- df[!is.na(df$time) & !is.na(df$event) & !is.na(df$risk), ]

  med <- median(df$risk)
  df$group <- factor(ifelse(df$risk > med, "High", "Low"), levels = c("Low", "High"))

  fit  <- survfit(Surv(time, event) ~ group, data = df)
  lr_p <- survdiff(Surv(time, event) ~ group, data = df)$pvalue
  cf   <- summary(coxph(Surv(time, event) ~ group, data = df))$conf.int[1, c(1, 3, 4)]
  hr_txt <- sprintf("HR = %.2f (%.2f-%.2f)", cf[1], cf[2], cf[3])

  # 曲线 + 删失标记；P/HR 放图下方 caption（图外，物理上不可能压曲线）
  p <- ggsurvplot(fit, data = df,
                  pval = FALSE,
                  risk.table = FALSE,
                  palette = c("#2980B9", "#C0392B"),
                  xlab = "Time (years)", ylab = "Overall survival",
                  legend = "none",
                  ggtheme = theme_tam(),
                  font.x = 9, font.y = 9, font.tickslab = 8,
                  censor = TRUE,
                  censor.size = 3,
                  size = 0.8,
                  break.time.by = 2,
                  xlim = c(0, max(df$time) * 1.02))

  # P/HR 放在 caption（图下方空白区），不占绘图区，不会压曲线
  p$plot <- p$plot +
    labs(caption = sprintf("log-rank P = %.3g\n%s", lr_p, hr_txt)) +
    theme(plot.caption = element_text(size = 8, hjust = 0, color = "black"))

  ggsave(file.path(fig_dir, paste0("KM_", g, ".pdf")),
         plot = p$plot, width = 90, height = 76, units = "mm", device = cairo_pdf)
  plot_list[[g]] <- p
  cat(g, ": 完成\n", sep = "")
}

# ---- 合并成 2×2 一张图（论文用，S1；已无 risk table，arrange 不再崩） ----
if (length(plot_list) == 4) {
  combo <- arrange_ggsurvplots(plot_list, ncol = 2, nrow = 2)
  ggsave(file.path(fig_dir, "KM_combined.pdf"),
         plot = combo, width = 180, height = 144, units = "mm", device = cairo_pdf)
  cat("合并图已保存\n")
}

cat("\n全部完成。输出目录:", fig_dir, "\n")
