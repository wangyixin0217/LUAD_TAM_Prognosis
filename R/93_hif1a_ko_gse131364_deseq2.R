# ============================================================
# 93_hif1a_ko_gse131364_deseq2.R
# 目的：给 92 的 FPKM 初读补 p 值。用 DESeq2 跑 raw_frags（整数计数），
#       拿「Hif1a-KO vs WT」每个刺激条件下 P8 核心基因的 log2FC + p 值 + padj。
#   输入同 92（read_group_tracking 长格式，raw_frags 是整数计数）。
#
# 【设计】30 样本（10 条件 × 3 重复）。design = ~ group（10 水平），
#   一次跑通做全数据 dispersion 估计，再用 contrast 抽每对 KO vs WT。
#   对比（负 log2FC = KO 里下调）：
#     Control: HIFKO vs WT
#     LPS:     HIFKO_LPS vs WT_LPS
#     IL10:    HIFKO_IL10 vs WT_IL10
#     IL4:     HIFKO_IL4 vs WT_IL4
#     IFG:     HIFKO_IFG vs WT_IFG
#
# 【caveat】每组 n=3，DESeq2 的 Wald 检验在这种小 n 下 p 值偏保守、波动大；
#   但 5~22 倍的效应足够大，核心基因大概率显著。padj 用 BH 全基因校正。
#   仍是小鼠→跨物种旁证。
#
# 依赖：BiocManager::install(c("DESeq2","org.Mm.eg.db"))（DESeq2 若未装）
# 输出：results/tables/gse131364_deseq2_p8.csv（P8 核心）+ _full_LPS.csv 等（全基因）
# 运行：RStudio，Ctrl+A。约 2-5 分钟（DESeq2 估计 48432 基因）。
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(org.Mm.eg.db)
  library(AnnotationDbi)
})

base     <- "."
data_dir <- file.path(base, "GSE131364")
tab_dir  <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. 读 5 个文件，构建 raw_frags 计数矩阵（30 样本）----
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
dat <- dat[!duplicated(dat[, c("tracking_id", "condition", "replicate")]), ]
dat$sample <- paste0(dat$condition, "_r", dat$replicate)

genes   <- sort(unique(dat$tracking_id))
samples <- sort(unique(dat$sample))
cnt <- matrix(0L, nrow = length(genes), ncol = length(samples),
              dimnames = list(genes, samples))
cnt[cbind(match(dat$tracking_id, genes), match(dat$sample, samples))] <-
  round(dat$raw_frags)
cat("计数矩阵:", nrow(cnt), "基因 x", ncol(cnt), "样本\n")

# ---- 2. colData：genotype / stimulation / group ----
group <- sub("_r[0-9]+$", "", samples)
genotype <- ifelse(grepl("^HIFKO", group), "HIFKO", "WT")
stim <- sub("^(HIFKO|WT)_?", "", group)
stim[stim == ""] <- "Control"
coldata <- data.frame(sample = samples, group = group,
                      genotype = genotype, stimulation = stim,
                      stringsAsFactors = FALSE)
coldata$group <- factor(coldata$group)
rownames(coldata) <- coldata$sample
print(table(coldata$genotype, coldata$stimulation))

# ---- 3. DESeq2 ----
dds <- DESeqDataSetFromMatrix(countData = cnt, colData = coldata, design = ~ group)
dds <- DESeq(dds)
cat("DESeq2 完成\n")

# ---- 4. 基因符号映射 ----
ens <- sub("\\..*$", "", genes)
sym <- mapIds(org.Mm.eg.db, keys = ens, keytype = "ENSEMBL",
              column = "SYMBOL", multiVals = "first")
symU <- toupper(sym); symU[is.na(symU)] <- ens[is.na(symU)]

p8 <- c("HIF1A","VEGFA","INHBA","LDHA","HK2","PGK1","BNIP3","PDK1","SLC2A1",
        "SLC2A3","ENO1","ALDOA","GAPDH","PLIN2","EREG","TIMP1","CXCL2","LGALS9",
        "HAVCR2","CD274","IL10","TGFB1","SPP1","CXCL8")
idx <- which(symU %in% p8)

comps <- list(
  Control = c("HIFKO",        "WT"),
  LPS     = c("HIFKO_LPS",    "WT_LPS"),
  IL10    = c("HIFKO_IL10",   "WT_IL10"),
  IL4     = c("HIFKO_IL4",    "WT_IL4"),
  IFG     = c("HIFKO_IFG",    "WT_IFG")
)

# ---- 5. 每对对比抽结果 ----
p8_rows <- list()
for (nm in names(comps)) {
  ko <- comps[[nm]][1]; wt <- comps[[nm]][2]
  res <- results(dds, contrast = c("group", ko, wt), alpha = 0.05)
  full <- data.frame(ensembl = ens, gene = symU,
                     baseMean = res$baseMean,
                     log2FoldChange = res$log2FoldChange,
                     lfcSE = res$lfcSE, pvalue = res$pvalue, padj = res$padj,
                     stringsAsFactors = FALSE)
  write.csv(full, file.path(tab_dir, paste0("gse131364_deseq2_full_", nm, ".csv")),
            row.names = FALSE)
  sub <- full[idx, ]
  sub <- sub[order(sub$log2FoldChange), ]
  p8_rows[[nm]] <- cbind(stimulation = nm, sub, stringsAsFactors = FALSE)

  cat("\n---", nm, "（P8 核心，按 log2FC 升序；负=KO 下调）---\n")
  print(data.frame(gene = sub$gene,
                   log2FC = round(sub$log2FoldChange, 3),
                   pvalue = signif(sub$pvalue, 3),
                   padj = signif(sub$padj, 3)), row.names = FALSE)
}

out <- do.call(rbind, p8_rows)
write.csv(out, file.path(tab_dir, "gse131364_deseq2_p8.csv"), row.names = FALSE)

cat("\n完成。P8 汇总存 gse131364_deseq2_p8.csv；每条件全基因存 gse131364_deseq2_full_*.csv\n")
cat("判读：LPS 下 LDHA/HK2/PGK1/VEGFA/BNIP3/PDK1/SLC2A1/ENO1 的 padj < 0.05 且 log2FC 大幅为负 → HIF1A 驱动 P8 缺氧臂，论文级证据。\n")
