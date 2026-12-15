# ============================================================
# 59_xgboost_ml.R
# 目的：方法敏感性补充 —— XGBoost(Cox) 与 LASSO/RSF 横向比
#   输入同为「9 程序打分（P2-P10）」，训练 TCGA → 3 外部队列 C-index
# 依赖：xgboost（缺则跳过）；survival / glmnet 已装
# 运行：本地 RStudio；首次需 install.packages("xgboost")
# ============================================================

suppressPackageStartupMessages({ library(survival) })

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
res_dir <- file.path(base, "results")
tab_dir <- file.path(res_dir, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

has_xgb <- requireNamespace("xgboost", quietly = TRUE)
if (!has_xgb) cat("【缺包】xgboost -> install.packages('xgboost')（跳过 XGBoost）\n")

d      <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))
sig    <- readRDS(file.path(res_dir, "rds", "signature_results.rds"))
scores <- d$scores; surv <- d$surv; cohorts <- names(scores)

feats   <- colnames(scores[["TCGA-LUAD"]])
tr_mean <- sig$tr_mean; tr_sd <- sig$tr_sd

scale_scores <- function(df, mu, sd) {
  df  <- as.matrix(df)
  cmn <- intersect(colnames(df), names(mu))
  sweep(sweep(df[, cmn, drop = FALSE], 2, mu[cmn], "-"), 2, sd[cmn], "/")
}
X <- lapply(scores, function(s) scale_scores(s, tr_mean, tr_sd))

x_tr <- X[["TCGA-LUAD"]]
t_tr <- surv[["TCGA-LUAD"]]$time
e_tr <- surv[["TCGA-LUAD"]]$event
ok_tr <- complete.cases(x_tr) & !is.na(t_tr) & !is.na(e_tr)
x_tr <- x_tr[ok_tr, , drop = FALSE]; t_tr <- t_tr[ok_tr]; e_tr <- e_tr[ok_tr]
cat("训练样本:", nrow(x_tr), " | 事件:", sum(e_tr), "\n")

# Harrell's C（coxph 自带，方向正确：高分=高风险→C>0.5）
ci <- function(risk_named, surv_df) {
  rn <- rownames(surv_df)
  r  <- as.numeric(risk_named[rn])
  t  <- surv_df$time; e <- surv_df$event
  ok <- !is.na(r) & !is.na(t) & !is.na(e)
  if (sum(ok) < 10) return(NA_real_)
  r <- r[ok]; t <- t[ok]; e <- e[ok]
  if (length(unique(r)) < 2) return(NA_real_)
  as.numeric(summary(coxph(Surv(t, e) ~ r))$concordance[1])
}

tab <- data.frame(cohort = cohorts, stringsAsFactors = FALSE)
tab$LASSO <- sapply(cohorts, function(g) ci(sig$risk[[g]], surv[[g]]))

if (has_xgb) {
  library(xgboost)
  cat("xgboost 版本:", as.character(packageVersion("xgboost")), "\n")
  xgb_res <- tryCatch({
    # survival:cox：label = 事件(0/1)，时间经 label_lower/upper_bound（右删失两者都=time）
    dtr <- xgb.DMatrix(x_tr, label = e_tr)
    setinfo(dtr, "label_lower_bound", t_tr)
    setinfo(dtr, "label_upper_bound", t_tr)

    params <- list(objective = "survival:cox", eval_metric = "cox-nloglik",
                   max_depth = 3, eta = 0.05, subsample = 0.8, colsample_bytree = 0.8)

    # ---- 选最优轮数：跑满 200 轮再取测试损失最小点（早停会让 cox-nloglik 卡在第 1 轮）----
    nb <- 100                                  # 默认
    cv <- tryCatch({
      set.seed(123)
      xgb.cv(data = dtr, nrounds = 200, nfold = 5, params = params, verbose = 0)
    }, error = function(e) { cat("  xgb.cv 失败（用默认 100 轮）:", conditionMessage(e), "\n"); NULL })
    if (!is.null(cv)) {
      ev <- cv$evaluation_log
      tc <- grep("^test_.*mean$", names(ev), value = TRUE)   # 如 test_cox_nloglik_mean
      if (length(tc) > 0 && nrow(ev) > 0) {
        it   <- ev[[1]]                        # 第一列 = 迭代号
        v    <- ev[[tc[1]]]
        imin <- which.min(v)
        nb   <- max(as.integer(it[imin]), 30L)  # 下限 30 棵，避免退化到 1 棵
        cat("  测试损失最小在 iter", it[imin], "(", signif(v[imin], 5), ")\n")
      }
    }
    nb <- as.integer(nb[1])
    cat("  采用 nrounds:", nb, "\n")

    set.seed(123)
    bst <- xgb.train(params = params, data = dtr, nrounds = nb, verbose = 0)
    # predict 返回线性预测(log hazard)，越大越危险 → ci() 方向正确
    lp <- lapply(X, function(xx)
      setNames(as.numeric(predict(bst, xgb.DMatrix(xx))), rownames(xx)))
    list(lp = lp, nrounds = nb)
  }, error = function(e) { cat("XGBoost 失败：", conditionMessage(e), "\n"); NULL })

  if (!is.null(xgb_res)) {
    tab$XGBoost <- sapply(cohorts, function(g) ci(xgb_res$lp[[g]], surv[[g]]))
    cat("XGBoost 最优 nrounds:", xgb_res$nrounds, "\n")
    # 方向自检：若外部队列 C 普遍 <0.5，说明 predict 方向反了，需乘 -1
    ext <- tab$XGBoost[cohorts != "TCGA-LUAD"]
    if (all(!is.na(ext)) && median(ext, na.rm = TRUE) < 0.5)
      cat("【提示】XGBoost 外部队列 C 中位 <0.5，预测方向可能相反，请检查。\n")
  }
}

cat("\n===== 方法对比 C-index（含 XGBoost）=====\n")
print(tab, row.names = FALSE)
write.csv(tab, file.path(tab_dir, "ml_combination_with_xgboost_cindex.csv"), row.names = FALSE)
cat("说明：TCGA 一栏为训练集内评估（偏乐观），看 3 个外部队列一致性才是重点。\n")
cat("      若 XGBoost 外部队列未系统性超过 LASSO，则佐证「特征区分度有限，换模型无益」。\n")
