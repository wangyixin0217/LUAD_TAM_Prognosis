# ============================================================
# redraw_3panels.R —— 只重出 3 个 panel，不重算任何耗时计算
#   ① discovery_2_nmf_heatmap：150mm → 88mm（读 nmf_k10.rds 的 W）
#   ② pancancer_p8_forest：180mm → 150mm（读 pancancer_p8_summary.csv）
#   ③ nomogram：178mm → 150mm（读已存盘 bulk 程序分/risk，cph 拟合秒级）
# 全部读已存盘结果，NMF/泛癌 Cox 不重跑。逐 section 跑，跑完看效果。
# ============================================================

base    <- "."
fig_dir <- file.path(base, "results", "figures")
tab_dir <- file.path(base, "results", "tables")
val_dir <- file.path(base, "validation_cohorts")
res_dir <- file.path(base, "results")
source(file.path("R", "theme_tam.R"))

# ============================================================
# ① discovery_2_nmf_heatmap —— 88mm（只读 nmf_k10.rds，不读 Seurat）
# ============================================================
library(ggplot2)
nmf <- readRDS(file.path(base, "nmf_k10.rds"))
W <- nmf$W
gname <- if (!is.null(rownames(W)) && length(rownames(W)) == nrow(W)) rownames(W) else nmf$genes
topN <- 3
row_idx <- unlist(lapply(seq_len(ncol(W)),
                         function(j) order(W[, j], decreasing = TRUE)[seq_len(topN)]))
subW <- W[row_idx, , drop = FALSE]
lab <- make.unique(gname[row_idx])
rownames(subW) <- lab
colnames(subW) <- paste0("P", seq_len(ncol(W)))

df2 <- expand.grid(gene = lab, program = colnames(subW), stringsAsFactors = FALSE)
df2$weight  <- as.vector(subW)
df2$gene    <- factor(df2$gene, levels = lab)
df2$program <- factor(df2$program, levels = colnames(subW))

p2 <- ggplot(df2, aes(program, gene, fill = weight)) +
  geom_tile() +
  geom_hline(yintercept = seq(3.5, 27.5, by = 3), color = "#888888", linewidth = 0.4) +
  scale_fill_gradientn(colors = c("white", "steelblue", "firebrick")) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "NMF program", y = NULL, fill = "NMF weight") +
  theme_tam() +
  theme(axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 8),   # 88mm 下基因名降到 8pt
        legend.key.height = grid::unit(0.8, "cm"),
        legend.key.width  = grid::unit(0.35, "cm"),
        legend.margin     = ggplot2::margin(0, 0, 0, -2))
ggsave(file.path(fig_dir, "discovery_2_nmf_heatmap.pdf"), p2,
       width = 88, height = 90, units = "mm", device = cairo_pdf)
cat("① 已重出 discovery_2_nmf_heatmap.pdf（88×90mm）\n\n")

# ============================================================
# ② pancancer_p8_forest —— 150mm（只读 pancancer_p8_summary.csv）
# ============================================================
p8 <- read.csv(file.path(tab_dir, "pancancer_p8_summary.csv"), stringsAsFactors = FALSE)

tcga_abbr <- c(
  "lung adenocarcinoma" = "LUAD", "lung squamous cell carcinoma" = "LUSC",
  "breast invasive carcinoma" = "BRCA", "pancreatic adenocarcinoma" = "PAAD",
  "kidney clear cell carcinoma" = "KIRC", "kidney papillary cell carcinoma" = "KIRP",
  "kidney chromophobe" = "KICH", "brain lower grade glioma" = "LGG",
  "glioblastoma multiforme" = "GBM", "uveal melanoma" = "UVM",
  "skin cutaneous melanoma" = "SKCM", "head & neck squamous cell carcinoma" = "HNSC",
  "colon adenocarcinoma" = "COAD", "rectum adenocarcinoma" = "READ",
  "stomach adenocarcinoma" = "STAD", "liver hepatocellular carcinoma" = "LIHC",
  "ovarian serous cystadenocarcinoma" = "OV", "uterine corpus endometrioid carcinoma" = "UCEC",
  "cervical & endocervical cancer" = "CESC",
  "bladder urothelial carcinoma" = "BLCA", "prostate adenocarcinoma" = "PRAD",
  "thyroid carcinoma" = "THCA", "sarcoma" = "SARC",
  "acute myeloid leukemia" = "LAML", "adrenocortical cancer" = "ACC",
  "mesothelioma" = "MESO", "testicular germ cell tumors" = "TGCT",
  "uterine carcinosarcoma" = "UCS", "cholangiocarcinoma" = "CHOL",
  "esophageal carcinoma" = "ESCA", "pheochromocytoma and paraganglioma" = "PCPG",
  "thymoma" = "THYM", "diffuse large B-cell lymphoma" = "DLBC"
)
short_cancer <- function(x) {
  out <- unname(tcga_abbr[x]); out[is.na(out)] <- x[is.na(out)]; out
}

p8$cancer <- factor(p8$cancer, levels = p8$cancer)
cols <- c(adverse = "#C0392B", protective = "#2E86AB", ns = "grey70")
p <- ggplot(p8, aes(x = HR, y = cancer, color = sig)) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey40") +
  geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0.25, linewidth = 0.7) +
  geom_point(size = 2.2) +
  scale_color_manual(values = cols, name = NULL,
                     labels = c(adverse = "Adverse", protective = "Protective", ns = "ns")) +
  scale_x_continuous(breaks = c(0.5, 1, 1.5, 2)) +
  scale_y_discrete(labels = short_cancer) +
  labs(x = "Hazard ratio (per SD of P8 score)", y = NULL) +
  theme_tam() +
  theme(legend.position = "top",
        axis.text.y = element_text(size = 8))
ggsave(file.path(fig_dir, "pancancer_p8_forest.pdf"), p,
       width = 150, height = 150, units = "mm", device = cairo_pdf)
cat("② 已重出 pancancer_p8_forest.pdf（150×150mm）\n\n")

# ============================================================
# ③ nomogram —— 150mm（读已存盘 bulk 程序分/risk；cph 拟合秒级，不重算程序分）
# ============================================================
library(survival)
library(rms)

d    <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))
sig  <- readRDS(file.path(res_dir, "rds", "signature_results.rds"))
tcga <- readRDS(file.path(val_dir, "TCGA-LUAD.rds"))

surv   <- d$surv[["TCGA-LUAD"]]
risk   <- sig$risk[["TCGA-LUAD"]]
common <- intersect(rownames(surv), names(risk))

clin <- tcga$clinical
key_clin <- substr(as.character(clin$sample), 1, 15)
idx <- match(common, key_clin)

stage_num <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("^STAGE[ ]*", "", x)
  x <- gsub("III", "3", x); x <- gsub("II", "2", x)
  x <- gsub("IV", "4", x);  x <- gsub("I", "1", x)
  suppressWarnings(as.integer(sub("([0-9]).*", "\\1", x)))
}
stg <- stage_num(clin$ajcc_pathologic_stage.diagnoses[idx])
stage <- factor(ifelse(stg %in% c(1, 2), "Early",
                ifelse(stg %in% c(3, 4), "Late", NA)),
                levels = c("Early", "Late"))
age <- suppressWarnings(as.numeric(clin$age_at_earliest_diagnosis_in_years.diagnoses.xena_derived[idx]))
gender <- factor(tolower(clin$gender.demographic[idx]))

df <- data.frame(time  = surv[common, "time"],
                 event = surv[common, "event"],
                 risk  = risk[common],
                 stage = stage, age = age, gender = gender)
df <- df[complete.cases(df), , drop = FALSE]

dd <- datadist(df); options(datadist = "dd")
f <- cph(Surv(time, event) ~ risk + stage + age + gender, data = df,
         x = TRUE, y = TRUE, surv = TRUE, time.inc = 365)
survfun <- Survival(f)

nom <- nomogram(f,
                fun = list(function(x) survfun(365,  x),
                           function(x) survfun(1095, x),
                           function(x) survfun(1825, x)),
                funlabel = c("1-yr OS", "3-yr OS", "5-yr OS"),
                fun.at = c(0.1, 0.3, 0.5, 0.7, 0.9),
                nint = 5)   # 连续变量(risk/age)只标 5 个刻度，-0.4/30 不再出现
# 解决刻度重叠的关键是 nint（连续轴刻度数）；height 5.0 收掉上下留白
cairo_pdf(file.path(fig_dir, "nomogram.pdf"), width = 7, height = 5.0)
plot(nom, cex.axis = 1.0, cex.var = 1.0, cex.subticks = 0.8, xfrac = 0.30)
dev.off()
cat("③ 已重出 nomogram.pdf（150mm 宽，cex 补偿）\n")

cat("\n===== 三个 panel 全部重出完成 =====\n")

# ============================================================
# ④ Fig7 的 B 精简：ROC 3合1 + calibration 3合1（DCA 已有，不用动）
#    timeROC / calibrate 需重跑（分钟级；曲线数据没存盘，只存了 AUC 数值到 CSV）
# ============================================================
library(timeROC)

troc <- timeROC(T = df$time, delta = df$event, marker = df$risk,
                cause = 1, weighting = "marginal",
                times = c(365, 1095, 1825), iid = TRUE)

# ④a ROC 三条曲线合成一张
roc_all <- do.call(rbind, lapply(c(365, 1095, 1825), function(tt) {
  j <- which(troc$times == tt)
  data.frame(FP = troc$FP[, j], TP = troc$TP[, j],
             year = sprintf("%d-year (AUC %.3f)", round(tt/365), as.numeric(troc$AUC[j])))
}))
p_roc <- ggplot(roc_all, aes(FP, TP, color = year)) +
  geom_line(linewidth = 1.0) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "1 - Specificity", y = "Sensitivity", color = NULL) +
  theme_tam() +
  theme(legend.position = c(0.70, 0.22), legend.text = element_text(size = 8))
ggsave(file.path(fig_dir, "timeROC_all.pdf"), p_roc,
       width = 85, height = 85, units = "mm", device = cairo_pdf, bg = "white")
cat("④a 已重出 timeROC_all.pdf（1/3/5 年三条 ROC 合成一张）\n")

# ④b calibration 三条合成一张
get_col <- function(cm, cand, pos) {
  cn <- colnames(cm)
  hit <- intersect(cand, cn)
  if (length(hit)) return(cm[, hit[1]])
  if (ncol(cm) >= pos) return(cm[, pos])
  NULL
}
cal_all <- do.call(rbind, lapply(c(365, 1095, 1825), function(u) {
  cal <- calibrate(f, cmethod = "KM", u = u, m = 70, B = 200)
  cm <- as.matrix(cal)
  data.frame(predicted = get_col(cm, c("mean.predicted", "predicted", "x"), 1),
             observed  = get_col(cm, c("KM", "observed", "y"), 2),
             year = sprintf("%d-year", round(u/365)))
}))
p_cal <- ggplot(cal_all, aes(predicted, observed, color = year)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_point(size = 2.0) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted survival", y = "Observed survival", color = NULL) +
  theme_tam() +
  theme(legend.position = "bottom", legend.text = element_text(size = 8))
ggsave(file.path(fig_dir, "calibration_all.pdf"), p_cal,
       width = 85, height = 90, units = "mm", device = cairo_pdf, bg = "white")
cat("④b 已重出 calibration_all.pdf（1/3/5 年三条校准线合成一张）\n")
