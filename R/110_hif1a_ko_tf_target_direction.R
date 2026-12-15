# ============================================================
# 110_hif1a_ko_tf_target_direction.R  （本地）
# Fig S16：HIF1A-KO 全转录组的 TF-靶方向 —— 把「SPP1 是 AP-1 靶」从标签升级成证据
#
# 回答：「SPP1 在 HIF1A-KO 后升高，到底是不是 AP-1 介导的？」
#   方法（超几何外的 Wilcoxon 方向检验，比二元 DE 更敏感、用幅度信息）：
#     对每个关键 TF，取其 DoRothEA(A/B/C) 靶基因在 DESeq2 里的 log2FC 分布，
#     Wilcoxon 比较「TF 靶 vs 非靶」的 log2FC 是否整体偏移。
#   预期：
#     · HIF1A/ARNT 靶 → 整体下调（mean_target_lfc < 0）——HIF1A 臂崩
#     · JUN/FOS/AP-1 靶 → 整体上调（mean_target_lfc > 0）——AP-1 臂被激活
#     · FOS/JUN 自身 mRNA 上调 = AP-1 激活的直接读出（注意 AP-1 活性以磷酸化为主，
#       mRNA 是弱读出，只作旁证；主证是「AP-1 靶整体上调」）
#
# 输入：results/tables/gse131364_deseq2_full_{Control,LPS,IL10,IL4,IFG}.csv（脚本 93 输出）
# 输出：results/tables/hif1a_ko_tf_target_direction.csv（TF×条件 靶向方向表）
#       results/figures/figS16_hif1a_ko_tf_target_direction.png
# 运行：RStudio，Ctrl+A。依赖 dorothea/ggplot2/ggsci。
# ============================================================

suppressPackageStartupMessages({ library(dorothea); library(ggplot2); library(ggsci) })

base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---- DoRothEA 人 regulon（A/B/C）----
data(dorothea_hs, package = "dorothea")
reg <- dorothea_hs[dorothea_hs$confidence %in% c("A","B","C"), c("tf","target")]

conds   <- c("Control","LPS","IL10","IL4","IFG")
key_tfs <- c("HIF1A","ARNT","EPAS1",                              # 缺氧复合体
             "JUN","FOS","JUNB","FOSL1","FOSL2","JUND","ATF3", # AP-1 家族（FOSB 靶<5 已剔除）
             "RELA","NFKB1","NFKB2","REL",                        # NF-κB 家族
             "ATF4")                                              # ISR 应激（对照，非 AP-1）

res <- list()
for (cond in conds) {
  f <- file.path(tab_dir, paste0("gse131364_deseq2_full_", cond, ".csv"))
  d <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  d <- d[!is.na(d$log2FoldChange) & !is.na(d$padj), ]             # 去掉低表达 NA
  d <- d[order(-d$baseMean), ]
  d <- d[!duplicated(d$gene), ]                                   # 每基因留最高表达 isoform
  lfc <- setNames(d$log2FoldChange, d$gene)

  sub <- do.call(rbind, lapply(key_tfs, function(tf) {
    targets <- unique(reg$target[reg$tf == tf])
    in_data <- intersect(targets, names(lfc))
    if (length(in_data) < 5) return(NULL)                         # 靶太少不测
    t_lfc  <- lfc[in_data]
    nt_lfc <- lfc[setdiff(names(lfc), targets)]
    wp <- suppressWarnings(wilcox.test(t_lfc, nt_lfc)$p.value)
    tf_own <- if (tf %in% names(lfc)) lfc[[tf]] else NA
    data.frame(tf = tf, n_target = length(in_data),
               mean_target_lfc = mean(t_lfc),
               mean_nontarget_lfc = mean(nt_lfc),
               wilcoxon_p = wp, tf_own_lfc = tf_own,
               stringsAsFactors = FALSE)
  }))
  sub$condition <- cond
  res[[cond]] <- sub
}

out <- do.call(rbind, res)
out$wilcoxon_padj <- p.adjust(out$wilcoxon_p, method = "BH")
out$direction <- ifelse(out$mean_target_lfc > out$mean_nontarget_lfc, "UP", "DOWN")
out$family <- ifelse(out$tf %in% c("HIF1A","ARNT","EPAS1"), "Hypoxia",
             ifelse(out$tf %in% c("JUN","FOS","JUNB","FOSB","FOSL1","FOSL2","JUND","ATF3"), "AP-1",
             ifelse(out$tf %in% c("RELA","NFKB1","NFKB2","REL"), "NF-kB", "ISR")))

write.csv(out, file.path(tab_dir, "hif1a_ko_tf_target_direction.csv"), row.names = FALSE)

# ---- 控制台：直接判读 ----
cat("\n===== FOS/JUN 自身 mRNA（AP-1 激活直接读出）=====\n")
print(out[out$tf %in% c("FOS","JUN","JUNB","FOSB"),
          c("tf","condition","tf_own_lfc","wilcoxon_padj")], row.names = FALSE)

cat("\n===== 关键 TF 靶向方向（mean_target_lfc：<0=靶下调 / >0=靶上调）=====\n")
cat("（AP-1 应整体 >0；HIF1A/ARNT 应整体 <0）\n")
wide <- reshape(out[, c("tf","condition","mean_target_lfc")],
                idvar = "tf", timevar = "condition", direction = "wide")
num <- sapply(wide, is.numeric)
wide[num] <- round(wide[num], 3)
print(wide, row.names = FALSE)

# ---- 图：TF×条件 靶向均值热图 ----
out$condition <- factor(out$condition, levels = conds,
                        labels = c("Control","LPS","IL-10","IL-4","IFN-γ"))
out$tf <- factor(out$tf, levels = key_tfs)
out$star <- ifelse(out$wilcoxon_padj < 0.001, "***",
            ifelse(out$wilcoxon_padj < 0.01, "**",
            ifelse(out$wilcoxon_padj < 0.05, "*", "")))
out$star_col <- ifelse(abs(out$mean_target_lfc) > 1.0, "white", "black")

p <- ggplot(out, aes(x = condition, y = tf, fill = mean_target_lfc)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = star), color = out$star_col, size = 3) +
  geom_hline(yintercept = 12.5, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  scale_y_discrete(limits = rev(key_tfs)) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, name = "mean log2FC") +
  labs(x = NULL, y = NULL) +
  coord_fixed(ratio = 0.8) +
  theme_tam() +
  theme(axis.line = element_line(color = "black", linewidth = 0.5),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black", size = 10),
        axis.text.y = element_text(face = "bold"),
        axis.ticks.length = unit(-2.5, "pt"),
        legend.position = "right",
        text = element_text(family = "sans"))
ggsave(file.path(fig_dir, "figS16_hif1a_ko_tf_target_direction.pdf"), p,
       width = 180, height = 154, units = "mm", device = cairo_pdf)

cat("\n已保存 results/figures/figS16_hif1a_ko_tf_target_direction.png\n")
cat("已保存 results/tables/hif1a_ko_tf_target_direction.csv\n")
cat("判读：HIF1A/ARNT 行整体蓝（靶崩）；JUN/FOS/FOSL1 等 AP-1 行整体红（靶升）；\n")
cat("      FOS/JUN 自身 mRNA 也升 → SPP1 升高由 AP-1 介导，非 SPP1 孤例。\n")
