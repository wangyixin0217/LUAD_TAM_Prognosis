# ============================================================
# 54_cross_k_validate_local.R  (本地 RStudio 运行)
# 目的：方案A 精简版 —— 第二段（本地）。读取脚本 42 云端跑出的
#   k∈{8,9,10,11} 各程序 top-50 基因 CSV，用「同一套」打分 + LASSO-Cox + 4 队列验证，
#   并新增「缺氧轴程序(P8)等不良程序是否在各 k 重现、系数是否恒 adverse」的判定。
#   直接回答「k=10 是不是 cherry-picking」。
#
# 前置：① 脚本 42 云端跑完，把 program_genes_top50_k{8,9,10,11}.csv 复制到 xinjihefenxi/ 根目录
#       ② 脚本 20/46 跑通过（validation_cohorts/ 下已有 TCGA-LUAD.rds、*_eset.rds、GPL*.soft.gz）
# 依赖：org.Hs.eg.db / AnnotationDbi / survival / glmnet / ggplot2
# 输出：results/tables/cross_k_*.csv + results/figures/cross_k_*.png
# ============================================================

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(survival)
  library(glmnet)
  library(ggplot2)
})

base    <- "."
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
val_dir <- file.path(base, "validation_cohorts")
res_dir <- file.path(base, "results")
tab_dir <- file.path(res_dir, "tables")
fig_dir <- file.path(res_dir, "figures")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 0) 参数 ----
kvec      <- c(8, 9, 10, 11)     # 与脚本 42 一致
SEED      <- 123                 # LASSO cv.glmnet 固定种子（与脚本 21/43 一致）
REF_PROGS <- c("P8", "P9", "P4") # 三个不良程序作「是否重现」参照：P8 缺氧(主导+0.756)/P9 热休克(+0.373)/P4 S100A8/9(+0.083)

# ---------- 工具函数 ----------
collapse_mean <- function(mat, group) {
  mat <- as.matrix(mat); g <- as.character(group); keep <- !is.na(g)
  mat <- mat[keep, , drop = FALSE]; g <- g[keep]; gf <- factor(g)
  s <- rowsum(mat, gf, reorder = TRUE); n <- as.vector(table(gf)[rownames(s)]); s / n
}
read_gpl_soft <- function(path) {
  con <- gzfile(path, "rt"); L <- readLines(con, warn = FALSE); close(con)
  tb <- which(L == "!platform_table_begin")[1]; te <- which(L == "!platform_table_end")[1]
  if (is.na(tb) || is.na(te)) stop("找不到平台表标记：", path)
  tab <- read.delim(text = paste(L[(tb + 1):(te - 1)], collapse = "\n"),
                    header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  id  <- as.character(tab[[grep("^ID$", colnames(tab), ignore.case = TRUE)[1]]])
  sc  <- grep("symbol", colnames(tab), ignore.case = TRUE)[1]
  sym <- trimws(sub("\\s*///.*$", "", as.character(tab[[sc]])))
  setNames(sym, id)[nzchar(sym)]
}
score_program <- function(mat_sym, genes) {
  g <- intersect(genes, rownames(mat_sym))
  if (length(g) < 3) return(list(score = rep(NA_real_, ncol(mat_sym)), n = length(g)))
  z <- t(scale(t(mat_sym[g, , drop = FALSE])))
  list(score = colMeans(z, na.rm = TRUE), n = length(g))
}
score_all <- function(mat_sym, prog_genes) {
  scores <- matrix(NA_real_, nrow = ncol(mat_sym), ncol = length(prog_genes))
  colnames(scores) <- names(prog_genes); rownames(scores) <- colnames(mat_sym)
  cov <- numeric(length(prog_genes)); names(cov) <- names(prog_genes)
  for (p in names(prog_genes)) { s <- score_program(mat_sym, prog_genes[[p]]); scores[, p] <- s$score; cov[p] <- s$n }
  list(scores = as.data.frame(scores), coverage = cov)
}
to_event <- function(x) {
  x <- trimws(as.character(x))
  dead  <- c("dead", "Dead", "1", "yes", "Yes", "TRUE", "True")
  alive <- c("alive", "Alive", "0", "no", "No", "FALSE", "False")
  ev <- rep(NA_real_, length(x)); ev[x %in% dead] <- 1; ev[x %in% alive] <- 0; ev
}
to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

# ============================================================
# 段 A：构建/载入 4 个 bulk 队列的 symbol 矩阵 + 生存（缓存）
# ============================================================
cache_file <- file.path(val_dir, "bulk_symbol_matrices.rds")
if (file.exists(cache_file)) {
  cat("命中缓存，直接载入 bulk symbol 矩阵:", cache_file, "\n")
  bulk <- readRDS(cache_file)
} else {
  cat("===== 段 A：构建 bulk symbol 矩阵（首次，读本地 GPL 缓存，无需联网）=====\n")
  mat_list <- list(); surv_list <- list()

  cat("\n[TCGA-LUAD]\n")
  tcga <- readRDS(file.path(val_dir, "TCGA-LUAD.rds"))
  cnt <- tcga$counts; rn <- rownames(cnt)
  if (grepl("^ENSG", rn[1])) {
    ens <- sub("\\..*$", "", rn)
    sym <- mapIds(org.Hs.eg.db, ens, "SYMBOL", "ENSEMBL", multiVals = "first")
    names(sym) <- rn; sym <- sym[!is.na(sym) & sym != ""]
  } else sym <- setNames(rn, rn)
  keep <- !is.na(sym[rownames(cnt)])
  cnt <- cnt[keep, , drop = FALSE]; grp <- sym[rownames(cnt)]
  mat_list[["TCGA-LUAD"]] <- collapse_mean(cnt, grp)
  colnames(mat_list[["TCGA-LUAD"]]) <- substr(colnames(mat_list[["TCGA-LUAD"]]), 1, 15)
  surv <- tcga$survival
  surv_list[["TCGA-LUAD"]] <- data.frame(time = to_num(surv$OS.time), event = to_num(surv$OS),
                                         row.names = rownames(surv))
  cat("TCGA symbol 矩阵:", dim(mat_list[["TCGA-LUAD"]]), "\n")

  array_cohorts <- list(
    GSE68465 = list(gpl = "GPL96",    time = "months_to_last_contact_or_death", time_unit = "months", event = "vital_status"),
    GSE72094 = list(gpl = "GPL15048", time = "survival_time_in_days",           time_unit = "days",   event = "vital_status"),
    GSE31210 = list(gpl = "GPL570",   time = "days before death/censor",        time_unit = "days",   event = "death")
  )
  for (g in names(array_cohorts)) {
    cat("\n[", g, "]\n", sep = "")
    f <- file.path(val_dir, paste0(g, "_eset.rds"))
    if (!file.exists(f)) { cat("  [缺失] ", f, "，跳过\n", sep = ""); next }
    res <- readRDS(f); expr <- res$expr; pdata <- res$pdata
    probe2sym <- read_gpl_soft(file.path(val_dir, paste0(array_cohorts[[g]]$gpl, ".soft.gz")))
    keep <- !is.na(probe2sym[rownames(expr)])
    expr <- expr[keep, , drop = FALSE]; sym <- probe2sym[rownames(expr)]
    mat_list[[g]] <- collapse_mean(expr, sym)

    cfg <- array_cohorts[[g]]
    if (!(cfg$time %in% colnames(pdata)) || !(cfg$event %in% colnames(pdata))) {
      cat("  [警告] 生存列缺失，跳过该队列\n"); mat_list[[g]] <- NULL; next
    }
    time <- to_num(pdata[[cfg$time]]); if (cfg$time_unit == "months") time <- time * 30.44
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
mat_list <- bulk$mat; surv_list <- bulk$surv
cohort_names <- names(mat_list)
cat("可用队列:", paste(cohort_names, collapse = ", "), "\n")

# ============================================================
# 段 B：原始 k=10 参照程序基因（P8/P9/P4）
# ============================================================
ref_df <- read.csv(file.path(base, "program_genes_top50.csv"),
                   stringsAsFactors = FALSE, check.names = FALSE)
ref_genes <- lapply(REF_PROGS, function(p) {
  g <- as.character(ref_df[[p]]); unique(g[!is.na(g) & g != ""])
})
names(ref_genes) <- REF_PROGS
cat("参照程序基因数:", paste(sprintf("%s=%d", names(ref_genes), lengths(ref_genes)), collapse = " "), "\n")

# ============================================================
# 段 C：逐 k 读云端 CSV → 打分 → LASSO → 4 队列验证 + 缺氧程序对应
# ============================================================
scale_scores <- function(df, mu, sd) {
  df <- as.matrix(df); cmn <- intersect(colnames(df), names(mu))
  sweep(sweep(df[, cmn, drop = FALSE], 2, mu[cmn], "-"), 2, sd[cmn], "/")
}
risk_of <- function(score_df, coefs, mu, sd) {
  xx <- scale_scores(score_df, mu, sd); cmn <- intersect(names(coefs), colnames(xx))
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
  if (n < 3) return(data.frame(cohort = name, N = n, events = ev, Cindex = NA,
                               HR_cont = NA, P_cont = NA, HR_binary = NA, logrank_P = NA))
  yy <- Surv(s$time, s$event)
  fc <- coxph(yy ~ risk)
  ci <- as.numeric(summary(fc)$concordance[1])
  hr_c <- exp(coef(fc)); p_c <- summary(fc)$coefficients[1, "Pr(>|z|)"]
  med <- median(risk); grp <- factor(ifelse(risk > med, "High", "Low"), levels = c("Low", "High"))
  hr_b <- NA_real_; lr_p <- NA_real_
  if (length(unique(grp)) == 2) {
    lr_p <- survdiff(yy ~ grp)$pvalue
    hr_b <- exp(coef(coxph(yy ~ grp)))
  }
  data.frame(cohort = name, N = n, events = ev,
             Cindex = round(ci, 3), HR_cont = round(hr_c, 3), P_cont = signif(p_c, 3),
             HR_binary = round(hr_b, 3), logrank_P = signif(lr_p, 3), stringsAsFactors = FALSE)
}

cindex_rows <- list(); corresp_rows <- list()
for (k in kvec) {
  cat("\n========== k =", k, "==========\n")
  f <- file.path(".", paste0("program_genes_top50_k", k, ".csv"))
  if (!file.exists(f)) { cat("  [缺失] ", f, "，跳过（请确认云端 CSV 已复制回本地）\n", sep = ""); next }
  prog_df <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  pg <- lapply(colnames(prog_df), function(p) {
    g <- as.character(prog_df[[p]]); unique(g[!is.na(g) & g != ""])
  })
  names(pg) <- colnames(prog_df)
  cat("程序数:", length(pg), "\n")

  # 参照程序 ↔ 当前 k 程序的对应（Jaccard，取最大者）
  for (rp in REF_PROGS) {
    jj <- sapply(pg, function(g) jaccard(g, ref_genes[[rp]]))
    best <- names(jj)[which.max(jj)]
    corresp_rows[[paste(k, rp)]] <- data.frame(k = k, ref_prog = rp,
      best_match = best, jaccard = round(max(jj), 3),
      n_shared = length(intersect(pg[[best]], ref_genes[[rp]])), stringsAsFactors = FALSE)
  }

  scores <- lapply(mat_list, function(m) score_all(m, pg)$scores)

  tr_scores <- as.matrix(scores[["TCGA-LUAD"]])
  na_prog <- colSums(is.na(tr_scores)) > 0
  if (any(na_prog)) cat("  训练集剔除 NA 程序(覆盖<3基因):", paste(names(na_prog)[na_prog], collapse = ", "), "\n")
  tr_scores <- tr_scores[, !na_prog, drop = FALSE]
  if (ncol(tr_scores) < 2) { cat("  有效程序 <2，k=", k, " 无法建签名，跳过\n", sep = ""); next }

  tr_surv <- surv_list[["TCGA-LUAD"]][rownames(tr_scores), , drop = FALSE]
  tr_y <- Surv(tr_surv$time, tr_surv$event)
  tr_mean <- colMeans(tr_scores); tr_sd <- apply(tr_scores, 2, sd)
  tr_x <- scale_scores(tr_scores, tr_mean, tr_sd)

  set.seed(SEED)
  cv <- cv.glmnet(tr_x, tr_y, family = "cox", alpha = 1, nfolds = 10, standardize = FALSE)
  coef_at <- function(lam) {
    fit <- glmnet(tr_x, tr_y, family = "cox", alpha = 1, lambda = lam, standardize = FALSE)
    b <- as.vector(coef(fit)); names(b) <- colnames(tr_x); b
  }
  coef_min <- coef_at(cv$lambda.min); coef_1se <- coef_at(cv$lambda.1se)
  coef_final <- coef_min; if (sum(coef_final != 0) == 0) coef_final <- coef_1se
  sel <- names(coef_final)[coef_final != 0]
  cat("  选中程序(", length(sel), "):", paste(sel, collapse = ", "), "\n", sep = "")

  for (rp in REF_PROGS) {
    idx <- paste(k, rp)
    best <- corresp_rows[[idx]]$best_match
    corresp_rows[[idx]]$selected <- best %in% sel
    corresp_rows[[idx]]$coef <- if (best %in% sel) round(coef_final[[best]], 3) else NA_real_
    corresp_rows[[idx]]$direction <- if (best %in% sel) ifelse(coef_final[[best]] > 0, "adverse(+)", "protective(-)") else NA_character_
  }

  res <- do.call(rbind, lapply(cohort_names, function(g)
    eval_cohort(g, scores[[g]], surv_list[[g]], coef_final, tr_mean, tr_sd)))
  res$k <- k; res$n_prog_selected <- length(sel); res$selected <- paste(sel, collapse = ";")
  cindex_rows[[as.character(k)]] <- res
  print(res[, c("cohort", "N", "events", "Cindex", "HR_cont", "P_cont", "logrank_P")], row.names = FALSE)
}

# ============================================================
# 段 D：输出 + 图 + 结论
# ============================================================
if (length(cindex_rows) == 0) stop("没有成功运行任何 k，请确认 program_genes_top50_k*.csv 已复制回本地")

res_all <- do.call(rbind, cindex_rows)
write.csv(res_all, file.path(tab_dir, "cross_k_cindex.csv"), row.names = FALSE)

corr_all <- do.call(rbind, corresp_rows)
write.csv(corr_all, file.path(tab_dir, "cross_k_program_correspondence.csv"), row.names = FALSE)

cat("\n===== 程序对应（缺氧轴等参照程序是否在各 k 重现）=====\n")
print(corr_all, row.names = FALSE)

cat("\n===== C-index 对比（k × 队列）=====\n")
wide <- reshape(res_all[, c("k", "cohort", "Cindex")], idvar = "k", timevar = "cohort", direction = "wide")
colnames(wide) <- sub("^Cindex\\.", "", colnames(wide))
print(wide, row.names = FALSE)

gdat <- res_all[res_all$cohort %in% cohort_names, ]
gdat$cohort <- factor(gdat$cohort, levels = cohort_names)
p1 <- ggplot(gdat, aes(x = k, y = Cindex, color = cohort, group = cohort)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey75", linewidth = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.8) +
  scale_x_continuous(breaks = kvec) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  scale_color_manual(values = c("TCGA-LUAD" = "#2166AC", "GSE68465" = "#B2182B",
                                "GSE72094" = "#1B7837", "GSE31210" = "#666666")) +
  labs(x = "NMF rank (k)", y = "C-index", color = NULL) +
  theme_tam() +
  theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "cross_k_cindex_by_k.pdf"), p1, width = 180, height = 129, units = "mm", device = cairo_pdf)

p2 <- ggplot(corr_all, aes(x = factor(k), y = jaccard, fill = ref_prog)) +
  geom_col(position = position_dodge(0.9), width = 0.6) +
  geom_text(aes(label = paste0(ref_prog, "→", best_match)), position = position_dodge(0.9), vjust = -0.3, size = 2.8) +
  scale_fill_manual(values = c("P8" = "#2F4F4F", "P9" = "#5C6B73", "P4" = "#A8B5A0"),
                    name = "Reference program") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "NMF rank (k)", y = "Jaccard overlap with reference program") +
  theme_tam() +
  theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "cross_k_program_jaccard.pdf"), p2, width = 180, height = 129, units = "mm", device = cairo_pdf)

cat("\n===== 结论（自动判定）=====\n")
p8 <- corr_all[corr_all$ref_prog == "P8", ]
if (all(p8$jaccard >= 0.2, na.rm = TRUE)) {
  cat("√ P8 缺氧轴在 k=", paste(p8$k, collapse = "/"),
      " 均重现（Jaccard≥0.2），对应程序:", paste(p8$best_match, collapse = "/"), "\n", sep = "")
} else {
  cat("△ P8 缺氧轴部分 k 重现较弱（Jaccard<0.2），需人工核对：\n"); print(p8, row.names = FALSE)
}
adverse_consistent <- all(p8$direction == "adverse(+)", na.rm = TRUE) && all(p8$selected, na.rm = TRUE)
if (adverse_consistent) {
  cat("√ 缺氧轴程序在各 k 均被 LASSO 选中、且系数方向恒为 adverse(+) → k=10 非 cherry-picking\n")
} else {
  cat("△ 缺氧轴程序在部分 k 未被选中或方向变化（见上表），结论对 k 敏感，需重选 k\n")
}
cat("\n表已存:", file.path(tab_dir, "cross_k_cindex.csv"),
    " / ", file.path(tab_dir, "cross_k_program_correspondence.csv"), "\n",
    "图已存:", file.path(fig_dir, "cross_k_cindex_by_k.png"),
    " / ", file.path(fig_dir, "cross_k_program_jaccard.png"), "\n", sep = "")
cat("\n注：本脚本用的是云端全量 38211 细胞重跑的 NMF（脚本 42），无子集 caveat。\n")
