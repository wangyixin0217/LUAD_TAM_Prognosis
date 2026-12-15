# ============================================================
# 92_hif1a_ko_gse131364_counts.R
# 目的：真·Hif1a-KO 自然实验（GSE131364）。读 Cuffdiff 的 read_group_tracking
#       长格式计数，比较「Hif1a-KO vs WT」下 P8 糖酵解/缺氧核心是否集体下调。
#   condition 列已编码 基因型×刺激：
#     WT / HIFKO            未刺激对照
#     WT_LPS / HIFKO_LPS    LPS（最关键：LPS 诱导 HIF1A+糖酵解，模拟 P8）
#     WT_IL4 / HIFKO_IL4    IL4
#     WT_IL10 / HIFKO_IL10  IL10
#     WT_IFG / HIFKO_IFG    IFNgamma
#   每个条件 3 重复（replicate 0/1/2）。用 FPKM 均值比 log2FC。
#
# 【caveat】小鼠数据 → 跨物种旁证；CXCL8 无鼠同源；FPKM 只是方向性初读，
#   若信号强可再做 DESeq2（raw_frags 整数计数）拿 p 值。
#   配套论文 Kim 2021 Am J Pathol 已独立支持本方向（HIF1α→糖酵解+缺氧应答+炎症）。
#
# 依赖（首次需装，一次即可）：
#   BiocManager::install("org.Mm.eg.db")   # Ensembl ID → 基因符号
# 输入：base/GSE131364/GSE131364_genes.read_group_tracking_{Control,LPS,IL10,IL4,IFG}.txt.gz
# 输出：results/tables/gse131364_hif1a_ko_foldchange.csv
# 运行：RStudio，Ctrl+A。约 1-2 分钟（读 5 个 gz + 建矩阵）。
# ============================================================

suppressPackageStartupMessages({
  library(org.Mm.eg.db)
  library(AnnotationDbi)
})

base    <- "."
data_dir <- file.path(base, "GSE131364")
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. 读 5 个 read_group_tracking 文件（Control 放最前，去重时保留它的 WT/HIFKO）----
conds_files <- c(
  Control = file.path(data_dir, "GSE131364_genes.read_group_tracking_Control.txt.gz"),
  LPS     = file.path(data_dir, "GSE131364_genes.read_group_tracking_LPS.txt.gz"),
  IL10    = file.path(data_dir, "GSE131364_genes.read_group_tracking_IL10.txt.gz"),
  IL4     = file.path(data_dir, "GSE131364_genes.read_group_tracking_IL4.txt.gz"),
  IFG     = file.path(data_dir, "GSE131364_genes.read_group_tracking_IFG.txt.gz")
)
miss <- !file.exists(conds_files)
if (any(miss)) stop("缺文件: ", paste(names(conds_files)[miss], collapse = ", "))

big <- list()
for (nm in names(conds_files)) {
  d <- read.delim(gzfile(conds_files[[nm]]), header = TRUE,
                  stringsAsFactors = FALSE, check.names = FALSE)
  big[[nm]] <- d
}
dat <- do.call(rbind, big)
# 去重：WT/HIFKO 在多个文件里重复出现，只保留 Control 文件那份
dat <- dat[!duplicated(dat[, c("tracking_id", "condition", "replicate")]), ]
cat("读入行数:", nrow(dat), "| 基因(Ensembl)数:", length(unique(dat$tracking_id)),
    "| 条件:", paste(sort(unique(dat$condition)), collapse = ", "), "\n")

# ---- 2. 每个 (基因, 条件) 的 FPKM 均值（3 重复）→ 矩阵 ----
tracking <- sort(unique(dat$tracking_id))
conds    <- sort(unique(dat$condition))
mtx <- matrix(NA_real_, nrow = length(tracking), ncol = length(conds),
              dimnames = list(tracking, conds))
for (c in conds) {
  sub <- dat[dat$condition == c, ]
  m   <- tapply(sub$FPKM, sub$tracking_id, mean)
  mtx[names(m), c] <- m
}
cat("表达矩阵:", nrow(mtx), "基因 x", ncol(mtx), "条件\n")

# ---- 3. Ensembl ID → 基因符号 ----
ens <- sub("\\..*$", "", rownames(mtx))       # 去掉 .版本号
sym <- mapIds(org.Mm.eg.db, keys = ens, keytype = "ENSEMBL",
              column = "SYMBOL", multiVals = "first")
sym[is.na(sym)] <- ens[is.na(sym)]
cat("映射到符号:", sum(!is.na(sym)), "/", length(sym), "\n")

# ---- 4. P8 糖酵解/缺氧核心基因（人→鼠，大小写统一匹配）----
p8 <- c("HIF1A","VEGFA","INHBA","LDHA","HK2","PGK1","BNIP3","PDK1","SLC2A1",
        "SLC2A3","ENO1","ALDOA","GAPDH","PLIN2","EREG","TIMP1","CXCL2","LGALS9",
        "HAVCR2","CD274","IL10","TGFB1","SPP1","CXCL8")
symU <- toupper(sym)
idx  <- which(symU %in% p8)
cat("\nP8 核心基因在矩阵里找到:", length(idx), "个 | 缺:",
    paste(setdiff(p8, symU[idx]), collapse = ", "), "\n\n")
if (length(idx) == 0) stop("一个 P8 基因都没映射到，请检查 org.Mm.eg.db 是否正常加载")

# ---- 5. Hif1a-KO vs WT 的 log2FC（每个刺激条件分开）----
comps <- list(
  Control = c("HIFKO",        "WT"),
  LPS     = c("HIFKO_LPS",    "WT_LPS"),
  IL10    = c("HIFKO_IL10",   "WT_IL10"),
  IL4     = c("HIFKO_IL4",    "WT_IL4"),
  IFG     = c("HIFKO_IFG",    "WT_IFG")
)
rows <- list()
for (nm in names(comps)) {
  ko <- comps[[nm]][1]; wt <- comps[[nm]][2]
  if (!(ko %in% colnames(mtx)) || !(wt %in% colnames(mtx))) { cat("[", nm, "] 缺条件，跳过\n", sep=""); next }
  lfc <- log2((mtx[idx, ko] + 1) / (mtx[idx, wt] + 1))
  rows[[nm]] <- data.frame(gene = symU[idx], stimulation = nm,
                           log2FC_Hif1aKO_vs_WT = round(lfc, 3),
                           FPKM_WT = round(mtx[idx, wt], 2),
                           FPKM_KO = round(mtx[idx, ko], 2),
                           stringsAsFactors = FALSE)
}
if (!length(rows)) stop("没有可对比的条件，检查 condition 列取值")
out <- do.call(rbind, rows)
write.csv(out, file.path(tab_dir, "gse131364_hif1a_ko_foldchange.csv"), row.names = FALSE)

cat("========== P8 基因 log2FC（Hif1a-KO vs WT；负值=敲除后下调，支持 HIF1A 驱动） ==========\n")
for (nm in unique(out$stimulation)) {
  cat("\n---", nm, "---\n")
  sub <- out[out$stimulation == nm, ]
  sub <- sub[order(sub$log2FC_Hif1aKO_vs_WT), ]
  print(sub, row.names = FALSE)
}
cat("\n判读：LPS 下糖酵解/缺氧核心(HIF1A/LDHA/HK2/PGK1/VEGFA/BNIP3/SLC2A1)普遍负值 → 支持 HIF1A 驱动 P8。\n")
cat("若 HIF1A 本身 log2FC 也接近 0 或为正，注意：KO 是 Fl/Fl 条件敲除，Hif1a mRNA 未必降（mRNA 层面敲除效率参差）。\n")
