# ============================================================
# 82_motif_validate_regulons.R
# 给候选 master regulator 的 DoRothEA 靶基因做「基序验证」(RcisTarget/cisTarget)
#
# 目的：把脚本 50/64 的「文献 regulon + 共表达相关」升级到「基序锚定的直接结合」。
#   基序验证只证明「该 TF 能结合该靶基因启动子」，是「直接结合」的机制锚，
#   不是因果证据——它仍是「相关 + 可结合」，推不出「该 TF 驱动 P8」。
#
# 【运行前必做两步】
#   ① 装包：
#        install.packages("BiocManager")
#        BiocManager::install("RcisTarget")
#   ② 下载基序数据库（约 1GB，浏览器直接打开链接下载，或 R 下载）：
#        https://resources.aertslab.org/cistarget/databases/old/homo_sapiens/hg38/refseq_r80/mc9nr/gene_based/hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather
#        放到 base 目录（见下面 db_path）
#
# 输出：
#   results/tables/motif_enrichment_summary.csv   每个候选 TF 基序富集摘要（NES/验证率）
#   results/motif_validated_regulons.rds          基序验证后的 TF→靶基因（供脚本 83）
# ============================================================

suppressPackageStartupMessages({
  library(RcisTarget)
  library(dorothea)
  library(data.table)
})

base    <- "."
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

db_path <- file.path(base, "hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather")
if (!file.exists(db_path)) stop("找不到基序数据库：", db_path, "\n请先下载（URL 见脚本头部）")

# ---- 1. 候选 TF（发动机候选 + 阴性对照）----
candidate_tfs <- c(
  "RELA","NFKB1","RELB","REL","NFKB2",         # NF-κB 家族
  "JUN","FOS","FOSL1","FOSL2","JUND","ATF4",    # AP-1 / ATF
  "HIF1A","EPAS1","ARNT",                       # 缺氧
  "STAT1","STAT2","IRF1","IRF9"                 # 阴性对照（IFN 轴，预期不验证）
)

# ---- 2. 读 DoRothEA regulon（自含：没有 rds 就现场从 dorothea 包推导并保存）----
reg_rds <- file.path(tab_dir, "dorothea_regulons.rds")

get_dorothea_df <- function() {
  norm <- function(x) {
    if (!is.data.frame(x)) return(NULL)
    tf <- if ("tf" %in% colnames(x)) as.character(x$tf)
          else if ("source" %in% colnames(x)) as.character(x$source) else NULL
    tg <- if ("target" %in% colnames(x)) as.character(x$target) else NULL
    if (is.null(tf) || is.null(tg)) return(NULL)
    mor <- if ("mor" %in% colnames(x)) as.numeric(x$mor) else rep(1, nrow(x))
    if (!"mor" %in% colnames(x) && all(c("is_stimulation", "is_inhibition") %in% colnames(x))) {
      mor <- as.numeric(x$is_stimulation) - as.numeric(x$is_inhibition)
    }
    conf <- if ("confidence" %in% colnames(x)) as.character(x$confidence)
            else if ("dorothea_level" %in% colnames(x)) as.character(x$dorothea_level)
            else rep("B", nrow(x))
    lik <- if ("likelihood" %in% colnames(x)) as.numeric(x$likelihood)
           else c(A = 0.9, B = 0.7, C = 0.5, D = 0.3, E = 0.1)[toupper(conf)]
    d <- data.frame(tf = tf, target = tg, mor = mor, confidence = conf,
                    likelihood = as.numeric(lik), stringsAsFactors = FALSE)
    d[!is.na(d$tf) & !is.na(d$target) & d$tf != "" & d$target != "", ]
  }
  z <- tryCatch({
    data("dorothea_hs", package = "dorothea", envir = environment())
    if (exists("dorothea_hs", inherits = FALSE)) dorothea_hs else NULL
  }, error = function(e) NULL)
  d <- norm(z); if (!is.null(d)) return(d)
  z <- tryCatch({
    f <- get("get_dorothea", envir = asNamespace("dorothea"))
    f(organism = "human", levels = c("A", "B", "C"))
  }, error = function(e) NULL)
  d <- norm(z); if (!is.null(d)) return(d)
  z <- tryCatch({
    o <- get("dorothea", envir = asNamespace("dorothea"))
    if (is.function(o)) NULL else as.data.frame(o)
  }, error = function(e) NULL)
  d <- norm(z); if (!is.null(d)) return(d)
  z <- tryCatch(
    read.delim("https://omnipathdb.org/interactions?datasets=dorothea&dorothea_levels=A,B",
               stringsAsFactors = FALSE), error = function(e) NULL)
  d <- norm(z); if (!is.null(d)) return(d)
  stop("无法获取 DoRothEA regulon")
}

if (file.exists(reg_rds)) {
  reg <- readRDS(reg_rds)
} else {
  reg <- get_dorothea_df()
  reg <- reg[reg$confidence %in% c("A", "B"), ]
  saveRDS(reg, reg_rds)
}
cat("DoRothEA A+B regulon 行数：", nrow(reg), "\n")

geneSets <- lapply(candidate_tfs, function(tf) unique(reg$target[reg$tf == tf]))
names(geneSets) <- candidate_tfs
geneSets <- geneSets[lengths(geneSets) >= 5]
cat("进入基序验证的候选 TF：", paste(names(geneSets), collapse = ", "), "\n")

# ---- 3. 基序排名 + 注释 ----
motifRankings <- importRankings(db_path)

motifAnnot <- tryCatch({
  data("motifAnnotations_hgnc_v9", package = "RcisTarget", envir = environment())
  get("motifAnnotations_hgnc_v9")
}, error = function(e) NULL)
if (is.null(motifAnnot)) {
  data("motifAnnotations_hgnc", package = "RcisTarget", envir = environment())
  motifAnnot <- get("motifAnnotations_hgnc")
}
cat("基序注释行数：", nrow(motifAnnot), "\n")

# ---- 4. cisTarget 基序富集 ----
# cisTarget 内部已依次跑完 calcAUC → addMotifAnnotation → addSignificantGenes，
# 返回的 data.table 已含 motif / NES / AUC / TF_highConf / TF_lowConf / enrichedGenes。
# 不要再手动 addMotifAnnotation：它期望 S4 aucScores 对象，传 data.table 会报
#   "auc@description: 没有适用于@的方法应用于类data.table"（这就是上次的报错来源）。
motifEnrich <- cisTarget(geneSets, motifRankings, motifAnnot = motifAnnot, nCores = 1)

# 高置信 TF 注释列名（不同版本可能不同）
hc_col <- intersect(c("TF_highConf", "tf_highConf"), colnames(motifEnrich))
if (length(hc_col) == 0) hc_col <- "TF"

cat("\n=== 每个候选 TF 的靶基因集富集到的基序（按 NES 降序，前 5）===\n")
for (tf in names(geneSets)) {
  sub <- motifEnrich[motifEnrich$geneSet == tf, ]
  sub <- sub[order(-sub$NES), ]
  if (nrow(sub) == 0) { cat(tf, "：无显著富集基序\n"); next }
  cat("\n", tf, "：\n")
  print(head(sub[, intersect(c("motif","NES","AUC",hc_col), colnames(sub))], 5), row.names = FALSE)
}

# ---- 5. 取出「带该 TF 自身基序」的靶基因（= motif-validated regulon）----
# enrichedGenes 已由 cisTarget 内部 addSignificantGenes 生成（逗号分隔字符串），
# 这里无需再跑 addSignificantGenes（它同样会因传 data.table 而非 S4 对象而出错）。
if (!"enrichedGenes" %in% colnames(motifEnrich)) {
  cat("\n[警告] 结果里没有 enrichedGenes 列，检查 RcisTarget 版本\n")
}

# 判断某基序注释是否包含该 TF（TF_highConf 形如 "RELA" 或 "RELA;NFKB1"）
# 稳健提取 enrichedGenes：兼容「list 列」(每个元素是字符向量) 和「分号分隔字符串」两种版本
extract_genes <- function(x) {
  if (is.list(x)) g <- unlist(lapply(x, as.character), use.names = FALSE)
  else             g <- unlist(strsplit(as.character(x), "[;,]"), use.names = FALSE)
  g <- trimws(g)
  unique(g[!is.na(g) & nzchar(g) & g != "NA" & g != "character(0)"])
}

# motif→TF 映射：直接读结构化的 motifAnnot 表（长表，含 annotationSource 列），
# 不要解析 TF_highConf 字符串（带 "(source)." 后缀，且正则 \s 在 R 里不是空白符，易错）。
if (!all(c("motif", "TF", "annotationSource") %in% colnames(motifAnnot))) {
  stop("motifAnnot 缺 motif/TF/annotationSource 列，无法做 motif→TF 映射")
}
hc_annot <- motifAnnot[motifAnnot$annotationSource %in% c("directAnnotation", "inferredBy_Orthology"), ]

validated <- list()
for (tf in names(geneSets)) {
  tf_motifs <- unique(hc_annot$motif[hc_annot$TF == tf])   # 高置信注释到该 TF 的 motif
  sub <- motifEnrich[motifEnrich$geneSet == tf & motifEnrich$motif %in% tf_motifs, ]
  validated[[tf]] <- if (nrow(sub) > 0) extract_genes(sub$enrichedGenes) else character(0)
}

cat("\n[诊断] 每个 TF 的高置信 motif 数 / 在靶集富集结果里命中的 motif 数：\n")
for (tf in names(geneSets)) {
  tf_motifs <- unique(hc_annot$motif[hc_annot$TF == tf])
  n_hit <- sum(motifEnrich$geneSet == tf & motifEnrich$motif %in% tf_motifs)
  cat("  ", tf, ": 高置信motif", length(tf_motifs), "个 / 命中", n_hit, "个\n")
}

# 诊断：确认基因名是干净的 symbol，且能对上 DoRothEA 靶（脚本 83 需要 >=10）
cat("\n[诊断] enrichedGenes 列类型：", class(motifEnrich$enrichedGenes), "\n")
cat("[诊断] 样例 enrichedGenes 值：\n"); print(head(motifEnrich$enrichedGenes, 3))
cat("[交叉核对] motif-validated 基因里能匹配 DoRothEA 靶的个数（脚本 83 需 >=10）：\n")
for (tf in names(validated)) {
  n_match <- sum(validated[[tf]] %in% reg$target[reg$tf == tf])
  cat("  ", tf, ": 验证", length(validated[[tf]]), "个 / 匹配DoRothEA靶", n_match, "个\n")
}

# ---- 6. 汇总 + 保存 ----
summary <- do.call(rbind, lapply(names(geneSets), function(tf) {
  n_total <- length(geneSets[[tf]])
  n_valid <- length(validated[[tf]])
  top <- motifEnrich[motifEnrich$geneSet == tf, ]
  top <- top[order(-top$NES), ]
  data.frame(
    TF = tf, n_DoRothEA_targets = n_total,
    n_validated_targets = n_valid,
    validated_ratio = ifelse(n_total > 0, round(n_valid / n_total, 3), NA),
    top_motif = if (nrow(top) > 0) top$motif[1] else NA,
    top_NES = if (nrow(top) > 0) round(top$NES[1], 2) else NA,
    top_TF = if (nrow(top) > 0 && length(hc_col) == 1) top[[hc_col]][1] else NA,
    stringsAsFactors = FALSE
  )
}))
write.csv(summary, file.path(tab_dir, "motif_enrichment_summary.csv"), row.names = FALSE)
cat("\n=== 基序验证摘要 ===\n")
print(summary, row.names = FALSE)

saveRDS(validated, file.path(base, "results", "motif_validated_regulons.rds"))
cat("\n已保存：results/motif_validated_regulons.rds + tables/motif_enrichment_summary.csv\n")
cat("\n判读：RELA/NFKB1 的 validated_ratio 应明显高于 STAT1/STAT2/IRF1（阴性对照）。\n")
cat("若 NF-κB 的验证率很低（接近对照），说明「NF-κB 直接结合 P8 基因」的证据站不住，要如实报告。\n")
