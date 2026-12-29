# ============================================================
# 43_robustness_compare.R  (本地运行)
# 目的：方案 A 的第二段 —— 把脚本 42 云端跑出的 k∈{5,7,10,13} 各自 top-50 程序基因，
#   用「完全同一套」打分 + LASSO-Cox + 3 独立队列验证，横向比较：
#   k 取其他值时签名在独立队列的表现是否更好/更差。
#
# 与论文原分析(20/21)的两处刻意区别（为保证跨 k 公平）：
#   ① 统一不剔除 P1 —— 让 LASSO 自己选程序（论文原 k=10 单独剔了 P1 细胞周期程序）
#   ② k=10 是脚本 42 的「全新重跑」（seed=123456, nrun=10），非论文原交互式 k=10
#
# 依赖：org.Hs.eg.db / AnnotationDbi / GEOquery / survival / glmnet / ggplot2
# 运行：本地 RStudio 全选运行；前置条件：
#   ① 脚本 42 的 4 个 CSV（program_genes_top50_k{5,7,10,13}.csv）已复制到 xinjihefenxi/ 根目录
#   ② 脚本 20 跑通过（validation_cohorts/ 下已有 TCGA-LUAD.rds 和 *_.eset.rds + GPL 缓存）
# ============================================================

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(GEOquery)
  library(survival)
  library(glmnet)
  library(ggplot2)
})

base    <- "."
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
val_dir <- file.path(base, "validation_cohorts")
res_dir <- file.path(base, "results")
dir.create(file.path(res_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(res_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

kvec <- c(8, 9, 10, 11)          # 围绕 10（为什么是 10 不是 9/11）；下载目录 里 k5~k11
SEED <- 123                       # LASSO cv.glmnet 固定种子（与脚本 21 一致）

# ---------- 工具函数（照搬脚本 20/21，一字不改） ----------
collapse_mean <- function(mat, group) {
  mat  <- as.matrix(mat)
  g    <- as.character(group)
  keep <- !is.na(g)
  mat  <- mat[keep, , drop = FALSE]
  g    <- g[keep]
  gf   <- factor(g)
  s <- rowsum(mat, gf, reorder = TRUE)
  n <- as.vector(table(gf)[rownames(s)])
  s / n
}
score_program <- function(mat_sym, genes) {
  g <- intersect(genes, rownames(mat_sym))
  if (length(g) < 3) return(list(score = rep(NA_real_, ncol(mat_sym)), n = length(g)))
  z <- t(scale(t(mat_sym[g, , drop = FALSE])))
  list(score = colMeans(z, na.rm = TRUE), n = length(g))
}
score_all <- function(mat_sym, prog_genes) {
  scores <- matrix(NA_real_, nrow = ncol(mat_sym), ncol = length(prog_genes))
  colnames(scores) <- names(prog_genes)
  rownames(scores) <- colnames(mat_sym)
  cov <- numeric(length(prog_genes)); names(cov) <- names(prog_genes)
  for (p in names(prog_genes)) {
    s <- score_program(mat_sym, prog_genes[[p]])
    scores[, p] <- s$score
    cov[p] <- s$n
  }
  list(scores = as.data.frame(scores), coverage = cov)
}
to_event <- function(x) {
  x <- trimws(as.character(x))
  dead  <- c("dead", "Dead", "1", "yes", "Yes", "TRUE", "True")
  alive <- c("alive", "Alive", "0", "no", "No", "FALSE", "False")
  ev <- rep(NA_real_, length(x))
  ev[x %in% dead]  <- 1
  ev[x %in% alive] <- 0
  ev
}
to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
fetch_gpl <- function(gpl_id, max_tries = 6) {
  soft <- file.path(val_dir, paste0(gpl_id, ".soft.gz"))
  if (file.exists(soft) && file.info(soft)$size < 1000) file.remove(soft)
  gpl <- NULL
  for (i in 1:max_tries) {
    cat("  [", gpl_id, "] 尝试 ", i, "/", max_tries, " ...\n", sep = "")
    ok <- tryCatch({
      gpl <- getGEO(gpl_id, destdir = val_dir, AnnotGPL = FALSE, getGPL = TRUE)
      TRUE
    }, error = function(e) { cat("    失败：", conditionMessage(e), "\n", sep = ""); FALSE })
    if (ok) break
    Sys.sleep(12)
  }
  if (is.null(gpl)) stop("  ", gpl_id, " 重试多次仍下载失败")
  tab <- Table(gpl)
  id_col  <- grep("^ID$", colnames(tab), ignore.case = TRUE)[1]
  sym_col <- grep("symbol", colnames(tab), ignore.case = TRUE)[1]
  if (is.na(sym_col)) sym_col <- grep("gene", colnames(tab), ignore.case = TRUE)[1]
  if (is.na(sym_col)) stop("  找不到 symbol 列：", paste(colnames(tab), collapse = ", "))
  id  <- as.character(tab[[id_col]])
  sym <- trimws(sub("\\s*///.*$", "", as.character(tab[[sym_col]])))
  out <- sym; names(out) <- id
  out <- out[nzchar(out)]
  cat("  ", length(out), " 个探针有 symbol\n", sep = "")
  out
}

# ---------- 段 A：加载 4 个 bulk 队列的 symbol 矩阵 + 生存（缓存，跑一次即可） ----------
cache_file <- file.path(val_dir, "bulk_symbol_matrices.rds")
if (file.exists(cache_file)) {
  cat("命中缓存，直接载入 bulk symbol 矩阵:", cache_file, "\n")
  bulk <- readRDS(cache_file)
} else {
  cat("===== 段 A：构建 bulk symbol 矩阵（首次，含 GPL 下载）=====\n")
  mat_list  <- list()
  surv_list <- list()

  # --- TCGA-LUAD（Ensembl→symbol） ---
  cat("\n[TCGA-LUAD]\n")
  tcga <- readRDS(file.path(val_dir, "TCGA-LUAD.rds"))
  cnt  <- tcga$counts
  rn   <- rownames(cnt)
  if (grepl("^ENSG", rn[1])) {
    ens <- sub("\\..*$", "", rn)
    sym <- mapIds(org.Hs.eg.db, ens, "SYMBOL", "ENSEMBL", multiVals = "first")
    names(sym) <- rn
    sym <- sym[!is.na(sym) & sym != ""]
  } else sym <- setNames(rn, rn)
  keep <- !is.na(sym[rownames(cnt)])
  cnt  <- cnt[keep, , drop = FALSE]
  grp  <- sym[rownames(cnt)]
  mat_list[["TCGA-LUAD"]] <- collapse_mean(cnt, grp)
  colnames(mat_list[["TCGA-LUAD"]]) <- substr(colnames(mat_list[["TCGA-LUAD"]]), 1, 15)
  surv <- tcga$survival
  surv_list[["TCGA-LUAD"]] <- data.frame(time = to_num(surv$OS.time),
                                         event = to_num(surv$OS),
                                         row.names = rownames(surv))
  cat("TCGA symbol 矩阵:", dim(mat_list[["TCGA-LUAD"]]), "\n")

  # --- 3 个 GEO 微阵列 ---
  array_cohorts <- list(
    GSE68465 = list(gpl = "GPL96",    time = "months_to_last_contact_or_death", time_unit = "months", event = "vital_status"),
    GSE72094 = list(gpl = "GPL15048", time = "survival_time_in_days",           time_unit = "days",   event = "vital_status"),
    GSE31210 = list(gpl = "GPL570",   time = "days before death/censor",        time_unit = "days",   event = "death")
  )
  for (g in names(array_cohorts)) {
    cat("\n[", g, "]\n", sep = "")
    f <- file.path(val_dir, paste0(g, "_eset.rds"))
    if (!file.exists(f)) { cat("  [缺失] ", f, "，跳过\n", sep = ""); next }
    res <- readRDS(f)
    expr <- res$expr; pdata <- res$pdata
    probe2sym <- fetch_gpl(array_cohorts[[g]]$gpl)
    keep <- !is.na(probe2sym[rownames(expr)])
    expr <- expr[keep, , drop = FALSE]
    sym  <- probe2sym[rownames(expr)]
    mat_list[[g]] <- collapse_mean(expr, sym)

    cfg <- array_cohorts[[g]]
    if (!(cfg$time %in% colnames(pdata)) || !(cfg$event %in% colnames(pdata))) {
      cat("  [警告] 生存列缺失，跳过该队列\n"); mat_list[[g]] <- NULL; next
    }
    time <- to_num(pdata[[cfg$time]])
    if (cfg$time_unit == "months") time <- time * 30.44
    event <- to_event(pdata[[cfg$event]])
    excl_col <- grep("exclude", colnames(pdata), ignore.case = TRUE, value = TRUE)
    excl_flag <- rep(FALSE, nrow(pdata))
    if (length(excl_col)) {
      excl_val <- trimws(tolower(as.character(pdata[[excl_col[1]]])))
      excl_flag <- grepl("exclude|^1$|^yes$|true", excl_val)
    }
    surv_df <- data.frame(time = time, event = event, row.names = rownames(pdata))
    surv_df <- surv_df[!excl_flag & !is.na(time) & !is.na(event), , drop = FALSE]
    surv_list[[g]] <- surv_df
    cat(g, " symbol 矩阵:", dim(mat_list[[g]]), "\n", sep = "")
  }

  bulk <- list(mat = mat_list, surv = surv_list)
  saveRDS(bulk, cache_file)
  cat("\n已缓存:", cache_file, "\n")
}
mat_list  <- bulk$mat
surv_list <- bulk$surv
cat("可用队列:", paste(names(mat_list), collapse = ", "), "\n")

# ---------- 段 B：逐 k 打分 → LASSO → 验证 ----------
scale_scores <- function(df, mu, sd) {
  df  <- as.matrix(df)
  cmn <- intersect(colnames(df), names(mu))
  sweep(sweep(df[, cmn, drop = FALSE], 2, mu[cmn], "-"), 2, sd[cmn], "/")
}
risk_of <- function(score_df, coefs, mu, sd) {
  xx <- scale_scores(score_df, mu, sd)
  cmn <- intersect(names(coefs), colnames(xx))
  risk <- as.numeric(xx[, cmn, drop = FALSE] %*% coefs[cmn])
  names(risk) <- rownames(xx)
  risk
}
eval_cohort <- function(name, score_df, surv_df, coefs, mu, sd) {
  risk <- risk_of(score_df, coefs, mu, sd)
  # Align by sample ID: avoid positional recycling when score_df has more samples than surv_df.
  common <- intersect(names(risk), rownames(surv_df))
  risk <- risk[common]; s <- surv_df[common, , drop = FALSE]
  ok <- !is.na(risk) & !is.na(s$time) & !is.na(s$event)
  risk <- risk[ok]; s <- s[ok, , drop = FALSE]
  n <- length(risk); ev <- sum(s$event == 1)
  if (n < 3) return(data.frame(cohort = name, N = n, events = ev,
                               Cindex = NA, HR_cont = NA, P_cont = NA,
                               HR_binary = NA, P_binary = NA, logrank_P = NA))
  yy <- Surv(s$time, s$event)
  fc  <- coxph(yy ~ risk)
  ci  <- as.numeric(summary(fc)$concordance[1])
  hr_c <- exp(coef(fc)); p_c <- summary(fc)$coefficients[1, "Pr(>|z|)"]
  med <- median(risk)
  grp <- factor(ifelse(risk > med, "High", "Low"), levels = c("Low", "High"))
  hr_b <- NA_real_; p_b <- NA_real_; lr_p <- NA_real_
  if (length(unique(grp)) == 2) {
    lr_p <- survdiff(yy ~ grp)$pvalue
    fb   <- coxph(yy ~ grp)
    hr_b <- exp(coef(fb)); p_b <- summary(fb)$coefficients[1, "Pr(>|z|)"]
  }
  data.frame(cohort = name, N = n, events = ev,
             Cindex = round(ci, 3), HR_cont = round(hr_c, 3), P_cont = signif(p_c, 3),
             HR_binary = round(hr_b, 3), P_binary = signif(p_b, 3),
             logrank_P = signif(lr_p, 3), stringsAsFactors = FALSE)
}

all_rows <- list()
coef_list <- list()
for (k in kvec) {
  cat("\n========== k =", k, "==========\n")

  # 读该 k 的 top-50 基因表（宽表 P1..Pk）
  f <- file.path(".", paste0("program_genes_top50_k", k, ".csv"))
  if (!file.exists(f)) { cat("  [缺失] ", f, "，跳过\n", sep = ""); next }
  prog_df <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  prog_genes <- lapply(colnames(prog_df), function(p) {
    g <- as.character(prog_df[[p]]); unique(g[!is.na(g) & g != ""])
  })
  names(prog_genes) <- colnames(prog_df)
  cat("程序数:", length(prog_genes), "\n")

  # 打分（所有队列）
  scores <- lapply(mat_list, function(m) score_all(m, prog_genes)$scores)
  # 只保留 4 队列都有的样本交集（同 20/21：TCGA 训练，其余验证）
  cohort_names <- names(scores)

  # 训练集（TCGA）—— 丢含 NA 的程序（覆盖 <3 基因），否则 glmnet 报错
  tr_scores <- as.matrix(scores[["TCGA-LUAD"]])
  na_prog <- colSums(is.na(tr_scores)) > 0
  if (any(na_prog)) {
    cat("  训练集剔除 NA 程序(覆盖<3基因):", paste(names(na_prog)[na_prog], collapse = ", "), "\n")
  }
  tr_scores <- tr_scores[, !na_prog, drop = FALSE]
  if (ncol(tr_scores) < 2) { cat("  有效程序 <2，k=", k, " 无法建签名，跳过\n", sep = ""); next }

  tr_surv <- surv_list[["TCGA-LUAD"]]
  tr_surv <- tr_surv[rownames(tr_scores), , drop = FALSE]
  tr_y <- Surv(tr_surv$time, tr_surv$event)

  tr_mean <- colMeans(tr_scores)
  tr_sd   <- apply(tr_scores, 2, sd)
  tr_x <- scale_scores(tr_scores, tr_mean, tr_sd)

  set.seed(SEED)
  cv <- cv.glmnet(tr_x, tr_y, family = "cox", alpha = 1, nfolds = 10, standardize = FALSE)
  coef_at <- function(lam) {
    fit <- glmnet(tr_x, tr_y, family = "cox", alpha = 1, lambda = lam, standardize = FALSE)
    b <- as.vector(coef(fit)); names(b) <- colnames(tr_x); b
  }
  coef_min <- coef_at(cv$lambda.min)
  coef_1se <- coef_at(cv$lambda.1se)
  coef_final <- coef_min
  if (sum(coef_final != 0) == 0) coef_final <- coef_1se
  sel <- names(coef_final)[coef_final != 0]
  cat("  选中程序(", length(sel), "):", paste(sel, collapse = ", "), "\n", sep = "")
  coef_list[[as.character(k)]] <- coef_final

  # 各队列评估
  res <- do.call(rbind, lapply(cohort_names, function(g)
    eval_cohort(g, scores[[g]], surv_list[[g]], coef_final, tr_mean, tr_sd)))
  res$k <- k
  res$n_prog_selected <- length(sel)
  res$selected <- paste(sel, collapse = ";")
  all_rows[[as.character(k)]] <- res
  print(res[, c("cohort", "N", "events", "Cindex", "HR_cont", "P_cont", "logrank_P")],
        row.names = FALSE)
}

if (length(all_rows) == 0) stop("没有成功运行任何 k，请先确认 4 个 CSV 已复制到本地")

# ---------- 段 C：对比表 + 图 ----------
res_all <- do.call(rbind, all_rows)
write.csv(res_all, file.path(res_dir, "tables", "robustness_all_k.csv"), row.names = FALSE)

# 宽表：k × 队列 C-index（核心对比）
wide <- reshape(res_all[, c("k", "cohort", "Cindex")],
                idvar = "k", timevar = "cohort", direction = "wide")
colnames(wide) <- sub("^Cindex\\.", "", colnames(wide))
# 附每个 k 的签名规模
size_tab <- unique(res_all[, c("k", "n_prog_selected", "selected")])
wide <- merge(wide, size_tab, by = "k")
wide <- wide[order(wide$k), ]
write.csv(wide, file.path(res_dir, "tables", "robustness_cindex_wide.csv"), row.names = FALSE)
cat("\n===== C-index 对比（宽表）=====\n")
print(wide, row.names = FALSE)

# 图：C-index vs k，每条队列一条线（虚线 = 0.5 随机水平）
gdat <- res_all[res_all$cohort %in% c("TCGA-LUAD", "GSE68465", "GSE72094", "GSE31210"), ]
gdat$cohort <- factor(gdat$cohort,
                      levels = c("TCGA-LUAD", "GSE68465", "GSE72094", "GSE31210"))
p <- ggplot(gdat, aes(x = k, y = Cindex, color = cohort, group = cohort)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_line(linewidth = 0.6) + geom_point(size = 1.8) +
  scale_x_continuous(breaks = kvec) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  scale_color_manual(values = c("TCGA-LUAD" = "#2166AC", "GSE68465" = "#B2182B",
                                "GSE72094" = "#1B7837", "GSE31210" = "#666666")) +
  labs(x = "NMF rank (k)", y = "C-index", color = NULL) +
  theme_tam() +
  theme(legend.position = "bottom")
ggsave(file.path(res_dir, "figures", "robustness_cindex_by_k.pdf"),
       p, width = 180, height = 129, units = "mm", device = cairo_pdf)
cat("\n图已存:", file.path(res_dir, "figures", "robustness_cindex_by_k.png"), "\n")
cat("表已存:", file.path(res_dir, "tables", "robustness_all_k.csv"),
    " / ", file.path(res_dir, "tables", "robustness_cindex_wide.csv"), "\n")
