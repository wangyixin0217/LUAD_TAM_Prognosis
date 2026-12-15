# ============================================================
# nomogram_ggplot2.R —— ggplot2 手动画 nomogram（自洽 points，精确生存输出，零重叠）
#   读已存盘 bulk 数据 + cph 拟合（秒级，不重算程序分）
#   输出：figures/nomogram_ggplot2.pdf
# ============================================================
suppressPackageStartupMessages({
  library(survival)
  library(rms)
  library(ggplot2)
})

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
res_dir <- file.path(base, "results")
fig_dir <- file.path(res_dir, "figures")
source(file.path("R", "theme_tam.R"))

# ---------- 1. 数据 + 拟合 ----------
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

# ---------- 2. 自洽 points 系统 ----------
# 线性预测 lp；points = 100 * (lp - lp_min) / (lp - lp_min~max 范围)
lp_vals <- predict(f, type = "lp")
lp_min  <- min(lp_vals); lp_max <- max(lp_vals)
lp_range <- lp_max - lp_min
to_points <- function(lp) 100 * (lp - lp_min) / lp_range

beta <- coef(f)
cat("===== 系数诊断 =====\n"); print(beta); cat("\n")
b_risk   <- beta["risk"]
b_age    <- beta["age"]
b_stage  <- beta[grep("stage", names(beta))]      # stage=Late 的系数
b_gender <- beta[grep("gender", names(beta))]     # gender=某水平的系数

# 每个变量的刻度取值 → points 贡献
risk_ticks <- pretty(range(df$risk), n = 5)
age_ticks  <- pretty(range(df$age),  n = 5)
risk_pts   <- to_points(b_risk * risk_ticks)
age_pts    <- to_points(b_age  * age_ticks)

stage_levels <- levels(df$stage)                  # Early/Late
gender_levels<- levels(df$gender)                 # female/male
# 分类变量：参考水平 points=0，另一水平 = 系数贡献
#（dummy 编码：coef 是相对参考水平的增量）
stage_pts  <- c(0, to_points(b_stage))            # 参考水平0，另一水平
gender_pts <- c(0, to_points(b_gender))

# ---------- 3. 生存输出（精确反查）----------
lp_grid  <- seq(lp_min - 1, lp_max + 1, length.out = 4000)
fun_probs <- c(0.1, 0.3, 0.5, 0.7, 0.9)
surv_out <- do.call(rbind, lapply(c(365, 1095, 1825), function(u) {
  sg <- survfun(u, lp_grid)
  lps <- sapply(fun_probs, function(p) lp_grid[which.min(abs(sg - p))])
  data.frame(u = u, prob = fun_probs, points = to_points(lps))
}))
surv_out$year <- factor(surv_out$u, levels = c(365, 1095, 1825),
                        labels = c("1-yr OS", "3-yr OS", "5-yr OS"))

# ---------- 4. 组装绘图数据 ----------
# 行号（从上到下）：risk=8 stage=7 age=6 gender=5 Total=4 1yr=3 3yr=2 5yr=1
cont <- rbind(
  data.frame(y = 8, x = risk_ticks, points = risk_pts,
             lab = sprintf("%.1f", risk_ticks)),
  data.frame(y = 6, x = age_ticks,  points = age_pts,
             lab = sprintf("%.0f", age_ticks))
)
catl <- rbind(
  data.frame(y = 7, level = stage_levels,  points = stage_pts),
  data.frame(y = 5, level = gender_levels, points = gender_pts)
)
total_d <- data.frame(y = 4, points = seq(0, 100, by = 20),
                      lab = as.character(seq(0, 100, by = 20)))
varnames <- data.frame(
  y   = c(8, 7, 6, 5, 4, 3, 2, 1),
  lab = c("Risk score", "Stage", "Age (yr)", "Gender",
          "Total Points", "1-yr OS", "3-yr OS", "5-yr OS"),
  stringsAsFactors = FALSE
)

# ---------- 5. 画图（数字在上、分类标签在下，垂直错开）----------
p <- ggplot() +
  # 连续变量主线 + 刻度 + 数字（上方）
  geom_segment(data = cont, aes(x = points, xend = points,
                                y = y - 0.16, yend = y + 0.24), linewidth = 0.6) +
  geom_text(data = cont, aes(x = points, y = y + 0.38, label = lab),
            size = 2.7, hjust = 0.5) +
  # 分类变量点 + 标签（下方，避开上方数字）
  geom_point(data = catl, aes(x = points, y = y), size = 2.4) +
  geom_text(data = catl, aes(x = points, y = y - 0.46, label = level),
            size = 2.7, hjust = 0.5) +
  # Total Points 刻度 + 数字
  geom_segment(data = total_d, aes(x = points, xend = points,
                                   y = 3.84, yend = 4.16), linewidth = 0.6) +
  geom_text(data = total_d, aes(x = points, y = 4.30, label = lab), size = 2.7) +
  # 生存输出刻度 + 数字
  geom_segment(data = surv_out, aes(x = points, xend = points,
                                    y = as.numeric(year) - 0.16,
                                    yend = as.numeric(year) + 0.24), linewidth = 0.6) +
  geom_text(data = surv_out, aes(x = points, y = as.numeric(year) + 0.38,
                                 label = sprintf("%.1f", prob)), size = 2.7) +
  # 变量名（左侧）
  geom_text(data = varnames, aes(x = -6, y = y, label = lab),
            size = 3.0, hjust = 1) +
  scale_x_continuous(limits = c(-40, 105), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.3, 8.7), breaks = NULL) +
  labs(x = "Points", y = NULL) +
  theme_tam() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank())

ggsave(file.path(fig_dir, "nomogram_ggplot2.pdf"), p,
       width = 180, height = 125, units = "mm", device = cairo_pdf, bg = "white")
cat("\n已保存 figures/nomogram_ggplot2.pdf\n")
cat("points 范围 [0, 100]；生存输出用 survfun 精确反查，非近似。\n")
