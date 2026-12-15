# ============================================================
# 36_nomogram.R
# 目的：7 程序签名 + 临床（stage/age/gender）→ Nomogram，
#       并补三件套：校准曲线 / 决策曲线(DCA) / 时间依赖 ROC-AUC
#   建模队列：TCGA-LUAD（唯一有完整临床字段的队列）
# 依赖：rms（nomogram+校准）、timeROC（时间依赖 AUC），缺则跳过并提示
#       DCA 用自写净获益函数（3 年时点二值化近似，免第三方包）
# 运行：本地 RStudio；首次需 install.packages(c("rms","timeROC"))
# ============================================================

suppressPackageStartupMessages({ library(survival); library(ggplot2) })
source(file.path("R", "theme_tam.R"))   # 统一主题

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
res_dir <- file.path(base, "results")
tab_dir <- file.path(res_dir, "tables")
fig_dir <- file.path(res_dir, "figures")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

has_rms  <- requireNamespace("rms",     quietly = TRUE)
has_troc <- requireNamespace("timeROC", quietly = TRUE)
if (!has_rms)  cat("【缺包】rms     -> install.packages('rms')（nomogram/校准）\n")
if (!has_troc) cat("【缺包】timeROC -> install.packages('timeROC')（时间依赖 ROC）\n")

# ---------- 数据 ----------
d    <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))
sig  <- readRDS(file.path(res_dir, "rds", "signature_results.rds"))
tcga <- readRDS(file.path(val_dir, "TCGA-LUAD.rds"))

surv   <- d$surv[["TCGA-LUAD"]]
risk   <- sig$risk[["TCGA-LUAD"]]
common <- intersect(rownames(surv), names(risk))

clin     <- tcga$clinical
key_clin <- substr(as.character(clin$sample), 1, 15)
idx      <- match(common, key_clin)

stage_num <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("^STAGE[ ]*", "", x)
  x <- gsub("III", "3", x); x <- gsub("II", "2", x)
  x <- gsub("IV", "4", x);  x <- gsub("I", "1", x)
  suppressWarnings(as.integer(sub("([0-9]).*", "\\1", x)))
}
stg   <- stage_num(clin$ajcc_pathologic_stage.diagnoses[idx])
stage <- factor(ifelse(stg %in% c(1, 2), "Early",
                ifelse(stg %in% c(3, 4), "Late", NA)),
                levels = c("Early", "Late"))
age    <- suppressWarnings(as.numeric(clin$age_at_earliest_diagnosis_in_years.diagnoses.xena_derived[idx]))
gender <- factor(tolower(clin$gender.demographic[idx]))

df <- data.frame(time  = surv[common, "time"],
                 event = surv[common, "event"],
                 risk  = risk[common],
                 stage = stage, age = age, gender = gender)
df <- df[complete.cases(df), , drop = FALSE]
cat("建模样本:", nrow(df), " | 事件:", sum(df$event), "\n")

# ---------- 1. 多因素 Cox（与脚本 23 同口径，供核对）----------
fit_cox <- coxph(Surv(time, event) ~ risk + stage + age + gender, data = df)
mv <- data.frame(
  variable = rownames(summary(fit_cox)$coefficients),
  HR = round(summary(fit_cox)$conf.int[, 1], 3),
  lo = round(summary(fit_cox)$conf.int[, 3], 3),
  hi = round(summary(fit_cox)$conf.int[, 4], 3),
  P  = signif(summary(fit_cox)$coefficients[, "Pr(>|z|)"], 3))
cat("\n===== 多因素 Cox（nomogram 变量）=====\n")
print(mv, row.names = FALSE)
write.csv(mv, file.path(tab_dir, "nomogram_multivariate_cox.csv"), row.names = FALSE)

# ---------- 2. Nomogram + 校准（rms）----------
if (has_rms) {
  suppressPackageStartupMessages(library(rms))
  dd <- datadist(df); options(datadist = "dd")
  f <- cph(Surv(time, event) ~ risk + stage + age + gender, data = df,
           x = TRUE, y = TRUE, surv = TRUE, time.inc = 365)
  survfun <- Survival(f)

  nom <- nomogram(f,
                  fun = list(function(x) survfun(365,  x),
                             function(x) survfun(1095, x),
                             function(x) survfun(1825, x)),
                  funlabel = c("1-yr OS", "3-yr OS", "5-yr OS"),
                  fun.at = c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9))
  cairo_pdf(file.path(fig_dir, "nomogram.pdf"), width = 7, height = 6.3)
  plot(nom, cex.axis = 1.0, cex.var = 1.0, cex.subticks = 0.8,
       xfrac = 0.25)
  dev.off()
  cat("已保存 figures/nomogram.png\n")

  # 校准（1/3/5 年各一张，KM 校准）
  for (u in c(365, 1095, 1825)) {
    cal <- calibrate(f, cmethod = "KM", u = u, m = 70, B = 200)
    cal_mat <- as.matrix(cal)
    cn <- colnames(cal_mat)
    cat("calibrate colnames:", paste(cn, collapse = ", "), " | dim:",
        paste(dim(cal_mat), collapse = "x"), "\n")
    get_col <- function(cand, pos) {
      hit <- intersect(cand, cn)
      if (length(hit)) return(cal_mat[, hit[1]])
      if (ncol(cal_mat) >= pos) return(cal_mat[, pos])
      NULL
    }
    pred <- get_col(c("mean.predicted", "predicted", "x"), 1)
    obs  <- get_col(c("KM", "observed", "y"), 2)
    cal_df <- data.frame(predicted = pred, observed = obs)
    p <- ggplot(cal_df, aes(predicted, observed)) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
      geom_point(size = 2.0, color = "#2166AC") +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      labs(x = "Predicted survival", y = "Observed survival",
           subtitle = sprintf("%d-year calibration", round(u / 365))) +
      theme_tam() +
      theme(plot.subtitle = element_text(hjust = 0.5, face = "bold", size = 11))
    ggsave(file.path(fig_dir, sprintf("calibration_%dy.pdf", round(u / 365))),
           p, width = 85, height = 85, units = "mm", device = cairo_pdf, bg = "white")
  }
  cat("已保存 figures/calibration_{1,3,5}y.png\n")
}

# ---------- 3. 时间依赖 ROC-AUC（timeROC）----------
if (has_troc) {
  suppressPackageStartupMessages(library(timeROC))
  troc <- timeROC(T = df$time, delta = df$event, marker = df$risk,
                  cause = 1, weighting = "marginal",
                  times = c(365, 1095, 1825), iid = TRUE)
  auc_tab <- data.frame(
    horizon = c("1-year", "3-year", "5-year"),
    AUC = round(as.numeric(troc$AUC), 3))
  # confint 返回的是百分比（×100），除 100 换成与 AUC 同单位的 0-1 小数
  ci_tab <- tryCatch(round(confint(troc, level = 0.95)$CI_AUC / 100, 3),
                     error = function(e) NULL)
  if (!is.null(ci_tab) && ncol(ci_tab) >= 2) {
    auc_tab$lo <- ci_tab[, 1]; auc_tab$hi <- ci_tab[, 2]
  }
  cat("\n===== 时间依赖 ROC-AUC（签名风险分）=====\n")
  print(auc_tab, row.names = FALSE)
  write.csv(auc_tab, file.path(tab_dir, "timeROC_auc.csv"), row.names = FALSE)

  for (tt in c(365, 1095, 1825)) {
    j <- which(troc$times == tt)
    roc_df <- data.frame(FP = troc$FP[, j], TP = troc$TP[, j])
    auc_val <- as.numeric(troc$AUC[j])
    p <- ggplot(roc_df, aes(FP, TP)) +
      geom_line(color = "#E41A1C", linewidth = 1.1) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
      annotate("text", x = 0.62, y = 0.16,
               label = sprintf("AUC = %.3f", auc_val), size = 3.5, fontface = "bold") +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      labs(x = "1 - Specificity", y = "Sensitivity",
           subtitle = sprintf("%d-year", round(tt / 365))) +
      theme_tam() +
      theme(plot.subtitle = element_text(hjust = 0.5, face = "bold", size = 11))
    ggsave(file.path(fig_dir, sprintf("timeROC_%dy.pdf", round(tt / 365))),
           p, width = 85, height = 85, units = "mm", device = cairo_pdf, bg = "white")
  }
  cat("已保存 figures/timeROC_{1,3,5}y.png\n")
}

# ---------- 4. DCA（dcurves 包，IPCW/KM 加权处理截尾，避免二值化剔除的选择偏倚）----------
if (requireNamespace("dcurves", quietly = TRUE)) {
  suppressPackageStartupMessages(library(dcurves))
  # risk 分数 -> 3 年事件概率（0-1）：dcurves 要求预测概率，不是风险分数
  fit_dca <- coxph(Surv(time, event) ~ risk, data = df)
  base <- basehaz(fit_dca, centered = FALSE)
  H0 <- base$hazard[which.min(abs(base$time - 1095))]
  lp <- predict(fit_dca, type = "lp")
  df$`Macrophage Signature` <- 1 - exp(-H0 * exp(lp))
  dca_fit <- dca(Surv(time, event) ~ `Macrophage Signature`, data = df, time = 1095,
                 thresholds = seq(0, 0.5, 0.02))
  # 诊断：先 as_tibble 去掉 "dca" 类（as.data.frame 对 dca 类无方法会报错）
  dca_tbl <- tibble::as_tibble(dca_fit)
  cat("dca_fit 列名：", paste(colnames(dca_tbl), collapse = ", "), "\n")
  print(head(dca_tbl, 3))
  # 手动从 dca_tbl 数据构建 ggplot（绕开 dcurves plot() 方法在 cairo_pdf 下渲染成空白 PDF 的 bug）
  dca_df <- dca_tbl[!is.na(dca_tbl$net_benefit), ]
  p_dca <- ggplot(dca_df, aes(x = threshold, y = net_benefit, color = label)) +
    geom_line(linewidth = 0.8) +
    labs(x = "Threshold probability", y = "Net benefit") +
    theme_tam() +
    theme(legend.position = "top", legend.title = element_blank())
  ggsave(file.path(fig_dir, "dca.pdf"), p_dca,
         width = 150, height = 100, units = "mm", device = cairo_pdf, bg = "white")
  cat("已保存 figures/dca.pdf（dcurves 数据 + 手动 ggplot，IPCW 加权处理截尾）\n")
} else {
  cat("【缺包】dcurves -> install.packages('dcurves')（生存 DCA 需 IPCW，勿用二值化剔除截尾）\n")
}

cat("\n===== 完成 =====\n")
