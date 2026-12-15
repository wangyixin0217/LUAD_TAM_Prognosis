# ============================================================
# 83_rescore_motif_regulons.R
# 用「基序验证后的 regulon」（脚本 82 产物）重算 P8 的 master regulator
#
# 两个复算（与脚本 50/64 直接对比）：
#   A. VIPER 活性：P8 vs 非P8（对照 50 的 viper_p8_tf_activity.csv）
#   B. 超几何富集：motif-validated 靶基因在 P8 top-50 的富集（对照 64）
#
# 输出：
#   results/tables/viper_p8_tf_activity_motif.csv
#   results/tables/regulon_enrichment_p8_motif.csv
#   results/figures/viper_p8_tf_barplot_motif.png
# ============================================================

suppressPackageStartupMessages({
  library(viper)
  library(Seurat)
  library(ggplot2)
})

base    <- "."
res_dir <- file.path(base, "results")
tab_dir <- file.path(res_dir, "tables"); fig_dir <- file.path(res_dir, "figures")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. 读 motif-validated regulon + DoRothEA 原始（取 mor/likelihood）----
validated <- readRDS(file.path(res_dir, "motif_validated_regulons.rds"))  # list TF -> 验证靶基因
reg       <- readRDS(file.path(tab_dir, "dorothea_regulons.rds"))

regulon <- list()
for (tf in names(validated)) {
  tg <- validated[[tf]]
  if (length(tg) < 10) next                       # VIPER minsize 10
  sub <- reg[reg$tf == tf & reg$target %in% tg, ]
  sub <- sub[!duplicated(sub$target), ]           # 去重
  if (nrow(sub) < 10) next
  regulon[[tf]] <- list(
    tfmode     = setNames(as.numeric(sub$mor), sub$target),
    likelihood = setNames(as.numeric(sub$likelihood), sub$target)
  )
}
cat("进入 VIPER 的 motif-validated TF（靶>=10）：", paste(names(regulon), collapse = ", "), "\n")
if (length(regulon) == 0) stop("没有任何 TF 的基序验证 regulon >=10 靶，检查脚本 82 结果")

# ---- 2. scRNA + NMF P8（同脚本 50）----
seu <- readRDS(file.path(base, "GSE243013_LUAD_TAM_seurat.rds"))
nmf <- readRDS(file.path(base, "nmf_k10.rds"))
H   <- nmf$H
prog_names <- nmf$programs
if (is.list(prog_names) && !is.null(names(prog_names))) prog_names <- names(prog_names)
if (is.null(prog_names) || length(prog_names) != nrow(H)) prog_names <- paste0("P", seq_len(nrow(H)))

p8_idx <- which(prog_names == "Program_8")
if (length(p8_idx) != 1) p8_idx <- grep("8", prog_names)[1]
if (length(p8_idx) != 1) stop("找不到 Program_8")
p8_name <- prog_names[p8_idx]

if (ncol(H) == ncol(seu)) {
  prog_of_cell <- prog_names[apply(H, 2, which.max)]
  names(prog_of_cell) <- colnames(seu)
  p8_score <- H[p8_idx, ]; names(p8_score) <- colnames(seu)
} else stop("ncol(H) != ncol(seu)")

set.seed(1)
n_total <- 8000
p8_all    <- which(prog_of_cell == p8_name)
nonp8_all <- which(prog_of_cell != p8_name)
nonp8_n   <- max(1, n_total - length(p8_all))
nonp8_keep <- sample(nonp8_all, min(nonp8_n, length(nonp8_all)))
cells_keep <- c(p8_all, nonp8_keep)
is_p8_cells <- setNames(prog_of_cell[cells_keep] == p8_name, names(prog_of_cell[cells_keep]))

target_genes <- unique(unlist(lapply(regulon, function(r) names(r$tfmode))))
tf_genes     <- names(regulon)
use_genes    <- intersect(unique(c(target_genes, tf_genes)), rownames(seu))
cnt_sub <- as.matrix(GetAssayData(seu, assay = "RNA", layer = "counts")[use_genes, cells_keep])
libsize <- if ("nCount_RNA" %in% colnames(seu@meta.data)) {
  seu@meta.data$nCount_RNA[cells_keep]
} else colSums(GetAssayData(seu, assay = "RNA", layer = "counts")[, cells_keep])
expr <- log2(sweep(cnt_sub, 2, libsize + 1, "/") * 1e6 + 1)

# ---- 3. VIPER 活性 + P8 vs 非P8 差异 ----
set.seed(1)
vpres <- viper::viper(expr, regulon, method = "scale", minsize = 10, verbose = FALSE)
tfs <- rownames(vpres)
res <- do.call(rbind, lapply(tfs, function(tf) {
  a <- vpres[tf, is_p8_cells]; b <- vpres[tf, !is_p8_cells]
  w <- wilcox.test(a, b)$p.value
  sp <- suppressWarnings(cor.test(as.numeric(vpres[tf, ]), p8_score[cells_keep], method = "spearman"))
  data.frame(TF = tf, P8_mean = mean(a), nonP8_mean = mean(b), diff = mean(a) - mean(b),
             Wilcoxon_P = w, Spearman_rho = unname(sp$estimate),
             Spearman_P = unname(sp$p.value), stringsAsFactors = FALSE)
}))
res$padj <- p.adjust(res$Wilcoxon_P, "BH")
res <- res[order(res$diff, decreasing = TRUE), ]
write.csv(res, file.path(tab_dir, "viper_p8_tf_activity_motif.csv"), row.names = FALSE)

key_tfs <- intersect(c("HIF1A","EPAS1","RELA","NFKB1","RELB","JUN","FOS","ATF4","STAT1","STAT2","IRF1"), tfs)
cat("\n===== 关键 TF 在 P8 的 motif-validated 活性（按 diff 排名）=====\n")
if (length(key_tfs)) print(res[res$TF %in% key_tfs, c("TF","diff","P8_mean","nonP8_mean","padj")], row.names = FALSE)

# 图
p <- ggplot(res, aes(x = reorder(TF, diff), y = diff, fill = diff > 0)) +
  geom_col(width = 0.7) + coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#C0392B", "FALSE" = "#2E86AB"), guide = "none") +
  labs(x = NULL, y = "TF activity difference (P8 - non-P8)",
       title = paste0("Master regulators of ", p8_name, " (motif-validated regulons)")) +
  theme_bw(base_size = 11)
ggsave(file.path(fig_dir, "viper_p8_tf_barplot_motif.pdf"), p, width = 180, height = 154, units = "mm", device = cairo_pdf)

# ---- 4. 超几何富集：motif-validated 靶在 P8 top-50 ----
prog <- read.csv(file.path(base, "program_genes_top50.csv"), check.names = FALSE)
p8 <- as.character(prog$P8); p8 <- p8[!is.na(p8) & p8 != ""]

genes <- readLines(gzfile(file.path(base, "GSE243013/GSE243013_genes.csv(1).gz")))
genes <- genes[-1]
N <- length(unique(genes))

enrich_res <- do.call(rbind, lapply(names(validated), function(tf) {
  targets <- intersect(validated[[tf]], genes)       # motif-validated 靶 ∩ 背景
  K <- length(targets); k <- sum(p8 %in% targets); n <- length(p8)
  if (K == 0) return(data.frame(TF = tf, K = 0, k = 0, fold = NA, p = NA))
  p_val <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
  fold  <- (k / n) / (K / N)
  data.frame(TF = tf, K = K, k = k, fold = fold, p = p_val)
}))
enrich_res$padj <- p.adjust(enrich_res$p, "BH")
enrich_res <- enrich_res[order(enrich_res$p), ]
write.csv(enrich_res, file.path(tab_dir, "regulon_enrichment_p8_motif.csv"), row.names = FALSE)
cat("\n===== motif-validated 靶基因在 P8 的富集（超几何）=====\n")
print(enrich_res, row.names = FALSE)

cat("\n已保存：tables/viper_p8_tf_activity_motif.csv + tables/regulon_enrichment_p8_motif.csv + figures/viper_p8_tf_barplot_motif.png\n")
cat("对比脚本 50/64 的旧结果：看 NF-κB 的优势是「保住了」还是「缩水了」，HIF 是「更弱」还是「没了」。\n")
