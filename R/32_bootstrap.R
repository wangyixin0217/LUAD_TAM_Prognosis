# ============================================================
# 32_bootstrap.R
# 任务：1000× 内部 bootstrap 乐观校正 C-index（Harrell optimism correction）
#   对 TCGA-LUAD 训练集，每次 bootstrap 重跑完整建模管线：
#     z-score（用 bootstrap 样本的 mean/sd）→ cv.glmnet(lambda.min) → 风险分
#   乐观度 = C(bootstrap 样本上自评) − C(原始全样本上评估)
#   乐观校正 C = 表观 C − mean(乐观度)
#   与 21_lasso_cox_signature.R 的管线完全一致（standardize=FALSE 手动标准化 + lambda.min）
# 输出：
#   results/tables/bootstrap_optimism.csv  每次 bootstrap 的 C/乐观度/选中程序数
#   results/rds/bootstrap_optimism.rds
#   results/figures/bootstrap_histogram.png bootstrap 检验 C 分布（诚实展示方差）
# 依赖：survival / glmnet / ggplot2
# 运行：本地 RStudio（B=1000，约 7-10 分钟；嫌慢可把 B 改成 500）
# ============================================================

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(ggplot2)
})

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
res_dir <- file.path(base, "results")
fig_dir <- file.path(res_dir, "figures")
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
tab_dir <- file.path(res_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

B <- 1000

# ---- 数据（与 21 脚本一致：TCGA 训练，9 程序，无 NA）----
d <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))
X <- as.matrix(d$scores[["TCGA-LUAD"]])
s <- d$surv[["TCGA-LUAD"]]
Y <- Surv(s$time, s$event)
n <- nrow(X)
cat("训练样本:", n, " | 程序数:", ncol(X), "\n")

# ---- 完整建模管线（在给定训练索引上重跑；idx 为行号向量）----
fit_pipeline <- function(Xtr, Ytr) {
  mu <- colMeans(Xtr)
  sd <- apply(Xtr, 2, sd)
  sd[sd == 0 | is.na(sd)] <- 1
  Xs <- sweep(sweep(Xtr, 2, mu, "-"), 2, sd, "/")
  cv <- suppressWarnings(cv.glmnet(Xs, Ytr, family = "cox", alpha = 1,
                                   nfolds = 10, standardize = FALSE))
  fit <- suppressWarnings(glmnet(Xs, Ytr, family = "cox", alpha = 1,
                                 lambda = cv$lambda.min, standardize = FALSE))
  beta <- as.vector(coef(fit)); names(beta) <- colnames(Xs)
  list(mu = mu, sd = sd, beta = beta, nsel = sum(beta != 0))
}

# ---- 给定模型在给定数据上的 Harrell's C（与 21/23 脚本同口径）----
c_index <- function(Xnew, Ynew, model) {
  if (model$nsel == 0) return(0.5)          # 坍缩为 null 模型 → C=0.5
  Xs <- sweep(sweep(Xnew, 2, model$mu, "-"), 2, model$sd, "/")
  risk <- as.numeric(Xs %*% model$beta)
  fc <- coxph(Ynew ~ risk)
  as.numeric(summary(fc)$concordance[1])
}

# ---- 表观 C（全样本自拟合，应 ≈ 0.644；seed=123 复现 21 脚本）----
set.seed(123)
m_full   <- fit_pipeline(X, Y)
apparent <- c_index(X, Y, m_full)
cat("表观 C-index =", round(apparent, 4),
    " | 全样本选中程序数 =", m_full$nsel, "\n")

# ---- bootstrap 循环 ----
idx_all <- seq_len(n)
boot <- vector("list", B)
set.seed(20260908)
for (b in seq_len(B)) {
  ib <- sample(idx_all, n, replace = TRUE)
  Xb <- X[ib, , drop = FALSE]; Yb <- Y[ib]
  m  <- fit_pipeline(Xb, Yb)
  c_boot <- c_index(Xb, Yb, m)     # bootstrap 样本自评（偏乐观）
  c_orig <- c_index(X,  Y,  m)     # 原始全样本检验
  boot[[b]] <- c(boot_app = c_boot, orig = c_orig,
                 optimism = c_boot - c_orig, nsel = m$nsel)
  if (b %% 100 == 0) cat("  ...", b, "/", B, "\n")
}
res <- do.call(rbind, boot)

opt_mean <- mean(res[, "optimism"])
sd_opt   <- sd(res[, "optimism"])
c_corrected <- apparent - opt_mean

cat("\n===== 乐观校正结果 =====\n")
cat("表观 C-index        =", round(apparent, 4), "\n")
cat("平均乐观度          =", round(opt_mean, 4), " (SD =", round(sd_opt, 4), ")\n")
cat("乐观校正 C-index    =", round(c_corrected, 4), "\n")
cat("校正后 95% CI(±1.96·SD) = [", round(c_corrected - 1.96 * sd_opt, 4), ",",
                                   round(c_corrected + 1.96 * sd_opt, 4), "]\n")
cat("bootstrap 检验 C 分布: 中位 =", round(median(res[, "orig"]), 4),
    " | 2.5% =", round(quantile(res[, "orig"], 0.025), 4),
    " | 97.5% =", round(quantile(res[, "orig"], 0.975), 4), "\n")
cat("bootstrap 模型未坍缩(nsel≥1)比例 =", round(mean(res[, "nsel"] >= 1), 3), "\n")
cat("\n每次 bootstrap 选中程序数分布:\n")
print(table(res[, "nsel"]))

# ---- 保存 ----
write.csv(as.data.frame(res), file.path(tab_dir, "bootstrap_optimism.csv"), row.names = FALSE)
saveRDS(list(apparent = apparent, optimism_mean = opt_mean, optimism_sd = sd_opt,
             corrected = c_corrected, res = res),
        file.path(res_dir, "rds", "bootstrap_optimism.rds"))

# ---- 直方图：bootstrap 检验 C 分布 ----
c_med  <- median(res[, "orig"])
c_lo   <- as.numeric(quantile(res[, "orig"], 0.025))
c_hi   <- as.numeric(quantile(res[, "orig"], 0.975))
n_null <- sum(res[, "nsel"] == 0)

chance_lab <- "Chance (C = 0.500)"
app_lab    <- sprintf("Apparent C = %.3f", apparent)
corr_lab   <- sprintf("Optimism-corrected C = %.3f", c_corrected)
line_df <- data.frame(
  x   = c(0.5, apparent, c_corrected),
  Key = factor(c(chance_lab, app_lab, corr_lab),
               levels = c(chance_lab, app_lab, corr_lab))
)

g <- ggplot(data.frame(c_test = res[, "orig"]), aes(x = c_test)) +
  geom_histogram(binwidth = 0.01, fill = "#2E86AB", color = "white", alpha = 0.85) +
  geom_vline(data = line_df,
             aes(xintercept = x, color = Key, linetype = Key), linewidth = 0.9) +
  scale_color_manual(values = setNames(c("grey40", "#C0392B", "#E67E22"),
                                       c(chance_lab, app_lab, corr_lab)), name = NULL) +
  scale_linetype_manual(values = setNames(c("dashed", "solid", "dotted"),
                                          c(chance_lab, app_lab, corr_lab)), name = NULL) +
  scale_x_continuous(limits = c(0.47, 0.72), breaks = seq(0.50, 0.70, 0.05)) +
  labs(x = "C-index of bootstrap-refit models (evaluated on the full TCGA sample)",
       y = "Count",
       title = "Bootstrap internal validation",
       subtitle = sprintf("Bootstrap test C-index: median %.3f (95%% CI %.3f–%.3f); null models (C = 0.5): %d/%d",
                          c_med, c_lo, c_hi, n_null, B)) +
  theme_tam() +
  theme(panel.grid.minor = element_blank(),
        plot.subtitle = element_text(size = 9),
        legend.position = c(0.02, 0.98),
        legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", color = "grey80", linewidth = 0.3),
        legend.key.width = unit(1.2, "cm"))
ggsave(file.path(fig_dir, "bootstrap_histogram.pdf"), g, width = 180, height = 106, units = "mm", device = cairo_pdf)

cat("\n已保存: bootstrap_optimism.csv / bootstrap_optimism.rds / bootstrap_histogram.png\n")
