# ============================================================
# 117_full_p8_ko_analysis.R
# Full-transcriptome evaluation of the human P8 program (top-50 genes)
# in the mouse BMDM Hif1a-knockout dataset GSE131364 (Figure S21).
#
# This is an exploratory cross-species sensitivity analysis: 48 of the 50 P8
# top-50 genes map to mouse orthologs and are tested across all five
# stimulation conditions; all ten human programs are analysed for context.
# The data are mouse bone-marrow-derived macrophages under cytokine
# stimulation, not tumor-associated macrophages; results do not establish a
# direct P8 perturbation or a global P8 collapse.
#
# Inputs (read-only; results/tables produced by 92/93):
#   program_genes_top50.csv
#   results/tables/gse131364_deseq2_full_{Control,LPS,IL10,IL4,IFG}.csv
#   results/tables/gse131364_deseq2_p8.csv (old restricted table, validation only)
#   GSE131364/GSE131364_family.soft.gz (optional provenance checksum)
#
# Outputs (results/tables):
#   gse131364_ko_mapping.csv
#   gse131364_ko_mapping_summary.csv
#   gse131364_ko_program_stats.csv
#   gse131364_ko_program_stats_one2one.csv
#   gse131364_ko_p8_sensitivity.csv
#   gse131364_ko_p8_genes.csv
#   gse131364_ko_p8_consistency.csv
#   gse131364_ko_condition_summary.csv
#   gse131364_ko_hif1a_control.csv
#   gse131364_ko_fgsea.csv
#   gse131364_ko_inputs_md5.csv
#   gse131364_ko_validation_checks.csv
#   gse131364_ko_session_info.txt
#
# Contrast (verified in 92/93 and the old restricted table): DESeq2 design
# ~ group (10 genotype x stimulation levels, 30 samples, n = 3 per group);
# results(contrast = c("group", "HIFKO[_STIM]", "WT[_STIM]")). A negative
# log2FoldChange therefore means LOWER in Hif1a-knockout than control.
# "WT" is the Lyz2Cre-only control; KO is Lyz2Cre:Hif1a(fl/fl).
#
# Dependencies: data.table, babelgene, org.Hs.eg.db, org.Mm.eg.db,
#               AnnotationDbi, fgsea
# Figure: 118_full_p8_ko_figure.R writes Figure S21.
# Run from the repository root after 92, 93 and 42b.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(babelgene)
  library(org.Hs.eg.db)
  library(org.Mm.eg.db)
  library(AnnotationDbi)
  library(fgsea)
})

options(stringsAsFactors = FALSE, datatable.print.nrows = 200)
set.seed(20261229)

base <- "."
tab_dir <- file.path(base, "results", "tables")
if (!dir.exists(tab_dir)) stop("Input table directory not found: ", tab_dir)
outdir <- tab_dir

conditions <- c("Control", "LPS", "IL10", "IL4", "IFG")
programs <- paste0("P", 1:10)
prog_levels <- programs
cond_levels <- conditions

cat("Output directory:", outdir, "\n")
cat("Input table directory:", tab_dir, "\n\n")

# ------------------------------------------------------------
# 1. Program gene lists (human top-50 per program)
# ------------------------------------------------------------
pg <- fread(file.path(base, "program_genes_top50.csv"), header = TRUE)
pg <- as.data.frame(pg)
stopifnot(all(programs %in% names(pg)))
program_genes <- setNames(lapply(programs, function(p) {
  x <- trimws(as.character(pg[[p]]))
  x[!is.na(x) & nzchar(x)]
}), programs)
stopifnot(all(lengths(program_genes) == 50L))
stopifnot(all(lengths(lapply(program_genes, unique)) == 50L))
cat("Program lists: 10 programs x 50 unique human symbols each;",
    "P8 =", length(program_genes$P8), "genes.\n")
cat("HIF1A present in any top-50 list:",
    any(vapply(program_genes, function(z) "HIF1A" %in% z, logical(1))), "\n\n")

# ------------------------------------------------------------
# 2. Human -> mouse ortholog mapping via babelgene
#    - Primary: babelgene::orthologs(top = TRUE, min_support = 3).
#      babelgene integrates up to 12 orthology resources (Ensembl,
#      HomoloGene, NCBI, OMA, OrthoDB, ...). top=TRUE keeps the
#      best-supported mouse ortholog(s); ties can yield two mouse genes.
#    - Strict 1:1 sensitivity: all-pairs mapping (top = FALSE) over
#      org.Hs.eg.db symbols; a pair is 1:1 when the human gene and the
#      mouse gene each occur in exactly one orthology pair genome-wide.
# ------------------------------------------------------------
all_human <- keys(org.Hs.eg.db, keytype = "SYMBOL")
all_pairs <- as.data.table(babelgene::orthologs(
  genes = all_human, species = "mouse", human = TRUE,
  min_support = 3, top = FALSE
))
all_pairs <- unique(all_pairs)
ep <- unique(all_pairs[, .(human_entrez, entrez)])
ep <- ep[!is.na(human_entrez) & !is.na(entrez)]
ep[, n_human_orthologs := .N, by = human_entrez]
ep[, n_mouse_orthologs := .N, by = entrez]
ep[, one_to_one := n_human_orthologs == 1L & n_mouse_orthologs == 1L]
cat("Genome-wide babelgene all-pairs:", nrow(ep), "unique human-mouse Entrez pairs;",
    sum(ep$one_to_one), "were 1:1 (",
    sprintf("%.1f%%", 100 * mean(ep$one_to_one)), ").\n")

map_list <- lapply(programs, function(p) {
  m <- as.data.table(babelgene::orthologs(
    genes = program_genes[[p]], species = "mouse", human = TRUE
  ))
  if (nrow(m) == 0L) return(NULL)
  m[, program := p]
  m
})
map_dt <- rbindlist(map_list, use.names = TRUE, fill = TRUE)
map_dt <- merge(
  map_dt,
  ep[, .(human_entrez, entrez, one_to_one)],
  by = c("human_entrez", "entrez"), all.x = TRUE, sort = FALSE
)
map_dt[is.na(one_to_one), one_to_one := FALSE]
setnames(
  map_dt,
  c("human_symbol", "human_entrez", "human_ensembl",
    "symbol", "entrez", "ensembl",
    "support_n", "support", "program", "one_to_one"),
  c("human_symbol", "human_entrez", "human_ensembl",
    "mouse_symbol", "mouse_entrez", "mouse_ensembl",
    "support_n", "support_sources", "program", "one_to_one")
)
map_dt <- map_dt[, .(
  program, human_symbol, human_entrez, human_ensembl,
  mouse_symbol, mouse_entrez, mouse_ensembl,
  support_n, support_sources, one_to_one
)]
setorder(map_dt, program, human_symbol, mouse_ensembl)

# ------------------------------------------------------------
# 3. Read the five full DESeq2 tables
# ------------------------------------------------------------
deseq <- list()
for (nm in conditions) {
  f <- file.path(tab_dir, paste0("gse131364_deseq2_full_", nm, ".csv"))
  if (!file.exists(f)) stop("Missing DESeq2 table: ", f)
  d <- fread(f)
  need <- c("ensembl", "gene", "baseMean", "log2FoldChange",
            "lfcSE", "pvalue", "padj")
  if (!all(need %in% names(d))) stop("Unexpected columns in ", f)
  deseq[[nm]] <- d
}
cat("DESeq2 tables: 5 conditions, each", nrow(deseq$LPS), "rows x",
    ncol(deseq$LPS), "columns.\n")

# "Tested" background: baseMean > 0 and non-missing log2FC. DESeq2
# independent filtering can set padj = NA for low-count genes; those genes
# still have a valid log2FoldChange and belong to the tested background for
# the rank-based shift test. Significance counts use padj where available.
tested_ids <- lapply(deseq, function(d) {
  d[["ensembl"]][!is.na(d[["log2FoldChange"]]) & d[["baseMean"]] > 0]
})
tested_identical <- all(vapply(tested_ids, function(z) identical(sort(z), sort(tested_ids$LPS)), logical(1)))
cat("Tested background per condition:",
    paste(sprintf("%s=%d", conditions, vapply(tested_ids, length, integer(1))), collapse = ", "), "\n")
cat("Tested gene-ID sets identical across the five conditions:", tested_identical, "\n")
tested_any <- unique(unlist(tested_ids, use.names = FALSE))
tested_all <- Reduce(intersect, tested_ids)

map_dt[, tested_any := mouse_ensembl %in% tested_any]
map_dt[, tested_all_conditions := mouse_ensembl %in% tested_all]

# Mapping summary per program (human top-50 -> mouse orthologs -> tested)
map_summary <- rbindlist(lapply(programs, function(p) {
  m <- map_dt[program == p]
  unm <- setdiff(program_genes[[p]], m$human_symbol)
  data.table(
    program = p,
    n_human_genes = length(program_genes[[p]]),
    n_human_mapped = length(unique(m$human_symbol)),
    n_human_unmapped = length(unm),
    unmapped_human_genes = paste(unm, collapse = ";"),
    n_mouse_orthologs = length(unique(m$mouse_ensembl)),
    n_mouse_tested_primary = length(unique(m[tested_all_conditions == TRUE, mouse_ensembl])),
    n_mouse_one_to_one = length(unique(m[one_to_one == TRUE, mouse_ensembl])),
    n_mouse_one_to_one_tested = length(unique(m[one_to_one == TRUE & tested_all_conditions == TRUE, mouse_ensembl])),
    n_human_genes_with_multiple_mouse_top_orthologs = sum(table(m$human_symbol) > 1L)
  )
}))
setorder(map_summary, program)

fwrite(map_dt, file.path(outdir, "gse131364_ko_mapping.csv"), na = "NA")
fwrite(map_summary, file.path(outdir, "gse131364_ko_mapping_summary.csv"), na = "NA")
cat("\nMapping summary:\n")
print(map_summary[, .(program, n_human_mapped, n_human_unmapped,
                      n_mouse_orthologs, n_mouse_tested_primary,
                      n_mouse_one_to_one, n_mouse_one_to_one_tested)])
cat("P8 unmapped human genes:", map_summary[program == "P8", unmapped_human_genes], "\n\n")

# ------------------------------------------------------------
# 4. Helper: competitive shift test for one program in one condition
#    - two-sided Wilcoxon rank-sum (program vs all other tested genes)
#    - directional one-sided p (alternative = "less")
#    - median log2FC, median difference, Hodges-Lehmann shift with 95% CI
#    - AUC / rank-biserial correlation
#    - Fisher exact OR for down vs up (program vs background)
# ------------------------------------------------------------
calc_stats <- function(cond, prog, set_ids, set_definition = "primary") {
  d <- deseq[[cond]]
  d <- d[baseMean > 0 & !is.na(log2FoldChange)]
  set_ids <- unique(set_ids)
  in_set <- d$ensembl %in% set_ids
  x_dt <- d[in_set]
  y_dt <- d[!in_set]
  x <- x_dt$log2FoldChange
  y <- y_dt$log2FoldChange
  padj_x <- x_dt$padj
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2L || n2 < 2L) stop("Insufficient genes for ", prog, " / ", cond)

  wt <- suppressWarnings(stats::wilcox.test(
    x, y, alternative = "two.sided", exact = FALSE, correct = TRUE, conf.int = TRUE
  ))
  wl <- suppressWarnings(stats::wilcox.test(
    x, y, alternative = "less", exact = FALSE, correct = TRUE
  ))

  # AUC = P(program LFC > background LFC) with 0.5 for ties
  rk <- rank(c(x, y), ties.method = "average")
  U <- sum(rk[seq_len(n1)]) - n1 * (n1 + 1) / 2
  auc <- U / (n1 * n2)
  rank_biserial <- 2 * auc - 1

  # Fisher OR for down- vs up-regulated (zeros excluded)
  tab <- matrix(c(sum(x < 0), sum(x > 0), sum(y < 0), sum(y > 0)),
                nrow = 2, byrow = TRUE)
  ft <- tryCatch(stats::fisher.test(tab), error = function(e) NULL)

  data.table(
    condition = cond,
    program = prog,
    set_definition = set_definition,
    n_mapped_mouse = length(unique(set_ids)),
    n_tested = n1,
    n_not_tested = length(unique(set_ids)) - n1,
    n_background = n2,
    n_down = sum(x < 0),
    n_up = sum(x > 0),
    n_zero = sum(x == 0),
    pct_down = 100 * sum(x < 0) / n1,
    n_padj_available = sum(!is.na(padj_x)),
    n_sig_down = sum(!is.na(padj_x) & padj_x < 0.05 & x < 0),
    n_sig_up = sum(!is.na(padj_x) & padj_x < 0.05 & x > 0),
    median_lfc = stats::median(x),
    mean_lfc = mean(x),
    q1_lfc = stats::quantile(x, 0.25, names = FALSE, type = 7),
    q3_lfc = stats::quantile(x, 0.75, names = FALSE, type = 7),
    median_bg_lfc = stats::median(y),
    median_diff = stats::median(x) - stats::median(y),
    HL_shift = unname(wt$estimate),
    HL_CI_low = unname(wt$conf.int[1]),
    HL_CI_high = unname(wt$conf.int[2]),
    AUC = auc,
    rank_biserial = rank_biserial,
    W = unname(wt$statistic),
    p_two_sided = wt$p.value,
    p_less = wl$p.value,
    OR_down_up = if (is.null(ft)) NA_real_ else unname(ft$estimate),
    OR_CI_low = if (is.null(ft)) NA_real_ else unname(ft$conf.int[1]),
    OR_CI_high = if (is.null(ft)) NA_real_ else unname(ft$conf.int[2]),
    fisher_p = if (is.null(ft)) NA_real_ else ft$p.value,
    p_down_set = sum(x < 0) / n1,
    p_down_bg = sum(y < 0) / n2
  )
}

add_adjustments <- function(dt) {
  dt <- copy(dt)
  dt[, padj_within_condition := stats::p.adjust(p_two_sided, method = "BH"), by = condition]
  dt[, padj_within_program := stats::p.adjust(p_two_sided, method = "BH"), by = program]
  dt[, padj_all_50 := stats::p.adjust(p_two_sided, method = "BH")]
  dt[, program := factor(program, levels = prog_levels)]
  dt[, condition := factor(condition, levels = cond_levels)]
  setorder(dt, program, condition)
  dt[]
}

# ------------------------------------------------------------
# 5. Primary analysis: all ten programs in all five conditions
# ------------------------------------------------------------
primary <- rbindlist(lapply(conditions, function(cond) {
  rbindlist(lapply(programs, function(prog) {
    calc_stats(cond, prog, map_dt[program == prog, mouse_ensembl], "primary")
  }))
}))
primary <- add_adjustments(primary)
fwrite(primary, file.path(outdir, "gse131364_ko_program_stats.csv"), na = "NA")
cat("\nPrimary program-level results (P8):\n")
print(primary[program == "P8", .(
  condition, n_tested, n_down, n_up, n_sig_down, n_sig_up,
  median_lfc, median_bg_lfc, median_diff, HL_shift, AUC, rank_biserial,
  p_two_sided, p_less, OR_down_up, padj_within_condition, padj_within_program, padj_all_50
)], digits = 3)
cat("\nProgram-level median log2FC and two-sided p (all programs x conditions):\n")
print(dcast(primary, program ~ condition, value.var = "median_lfc"), digits = 2)
cat("\nProgram-level two-sided p (all programs x conditions):\n")
print(dcast(primary, program ~ condition, value.var = "p_two_sided"), digits = 2)
cat("\nProgram-level BH-adjusted p across all 50 tests:\n")
print(dcast(primary, program ~ condition, value.var = "padj_all_50"), digits = 3)

# ------------------------------------------------------------
# 6. Sensitivities
#    (a) strict 1:1 orthologs, all ten programs x five conditions
#    (b) P8 only: exclude Hif1a (not present; identical), 1:1,
#        support_n >= 6, and 1:1 + support_n >= 6
# ------------------------------------------------------------
get_set <- function(prog, definition) {
  m <- map_dt[program == prog]
  if (definition == "one_to_one") m <- m[one_to_one == TRUE]
  if (definition == "support_n_ge_6") m <- m[support_n >= 6]
  if (definition == "one_to_one_support_n_ge_6") m <- m[one_to_one == TRUE & support_n >= 6]
  if (definition == "exclude_Hif1a") m <- m[tolower(mouse_symbol) != "hif1a"]
  unique(m$mouse_ensembl)
}

one2one <- rbindlist(lapply(conditions, function(cond) {
  rbindlist(lapply(programs, function(prog) {
    calc_stats(cond, prog, get_set(prog, "one_to_one"), "one_to_one")
  }))
}))
one2one <- add_adjustments(one2one)
fwrite(one2one, file.path(outdir, "gse131364_ko_program_stats_one2one.csv"), na = "NA")
cat("\nP8 strict 1:1 sensitivity:\n")
print(one2one[program == "P8", .(
  condition, n_tested, n_down, n_up, n_sig_down, n_sig_up,
  median_lfc, median_diff, AUC, rank_biserial, p_two_sided, p_less,
  OR_down_up, padj_within_condition, padj_all_50
)], digits = 3)

p8_sens <- rbindlist(lapply(
  c("primary", "exclude_Hif1a", "one_to_one", "support_n_ge_6", "one_to_one_support_n_ge_6"),
  function(def) {
    rbindlist(lapply(conditions, function(cond) {
      s <- calc_stats(cond, "P8", get_set("P8", def), def)
      s[, n_Hif1a_removed := if (def == "exclude_Hif1a") {
        sum(tolower(map_dt[program == "P8", mouse_symbol]) == "hif1a")
      } else 0L]
      s
    }))
  }
))
p8_sens[, condition := factor(condition, levels = cond_levels)]
p8_sens[, set_definition := factor(
  set_definition,
  levels = c("primary", "exclude_Hif1a", "one_to_one",
             "support_n_ge_6", "one_to_one_support_n_ge_6")
)]
setorder(p8_sens, set_definition, condition)
fwrite(p8_sens, file.path(outdir, "gse131364_ko_p8_sensitivity.csv"), na = "NA")
cat("\nP8 sensitivity summary:\n")
print(p8_sens[, .(
  set_definition, condition, n_tested, n_down, n_up, n_sig_down, n_sig_up,
  median_lfc, AUC, p_two_sided, OR_down_up
)], digits = 3)

# ------------------------------------------------------------
# 7. P8 per-gene results and consistency across conditions
# ------------------------------------------------------------
p8_map <- map_dt[program == "P8"]
p8_genes <- rbindlist(lapply(conditions, function(cond) {
  d <- deseq[[cond]][, .(
    mouse_ensembl = ensembl, deseq_gene = gene, baseMean,
    log2FoldChange, lfcSE, pvalue, padj
  )]
  z <- merge(p8_map, d, by = "mouse_ensembl", all.x = TRUE, sort = FALSE)
  z[, condition := cond]
  z
}), fill = TRUE)
p8_genes[, tested := !is.na(log2FoldChange) & baseMean > 0]
p8_genes[, sig := tested & !is.na(padj) & padj < 0.05]
p8_genes[, direction := fifelse(!tested, NA_character_,
                                fifelse(log2FoldChange < 0, "down",
                                        fifelse(log2FoldChange > 0, "up", "zero")))]
p8_genes[, condition := factor(condition, levels = cond_levels)]
p8_genes <- p8_genes[, .(
  condition, human_symbol, human_entrez, human_ensembl,
  mouse_symbol, mouse_entrez, mouse_ensembl,
  support_n, one_to_one, baseMean, log2FoldChange, lfcSE,
  pvalue, padj, tested, sig, direction
)]
setorder(p8_genes, human_symbol, condition)
fwrite(p8_genes, file.path(outdir, "gse131364_ko_p8_genes.csv"), na = "NA")

p8_wide <- dcast(
  p8_genes[tested == TRUE],
  human_symbol + mouse_symbol + mouse_ensembl + one_to_one ~ condition,
  value.var = "log2FoldChange"
)
p8_padj_wide <- dcast(
  p8_genes[tested == TRUE],
  human_symbol + mouse_symbol + mouse_ensembl ~ condition,
  value.var = "padj"
)
setnames(p8_wide, conditions, paste0("lfc_", conditions))
setnames(p8_padj_wide, conditions, paste0("padj_", conditions))
p8_cons <- merge(
  p8_wide,
  p8_padj_wide,
  by = c("human_symbol", "mouse_symbol", "mouse_ensembl"), all = TRUE
)
p8_cons <- merge(
  p8_cons,
  p8_genes[tested == TRUE, .(
    n_conditions_tested = .N,
    n_down = sum(log2FoldChange < 0),
    n_up = sum(log2FoldChange > 0),
    n_zero = sum(log2FoldChange == 0),
    n_sig_down = sum(!is.na(padj) & padj < 0.05 & log2FoldChange < 0),
    n_sig_up = sum(!is.na(padj) & padj < 0.05 & log2FoldChange > 0),
    median_lfc = stats::median(log2FoldChange),
    min_lfc = min(log2FoldChange),
    max_lfc = max(log2FoldChange),
    n_conditions_significant_down = sum(!is.na(padj) & padj < 0.05 & log2FoldChange < 0),
    n_conditions_significant_up = sum(!is.na(padj) & padj < 0.05 & log2FoldChange > 0)
  ), by = .(human_symbol, mouse_symbol, mouse_ensembl)],
  by = c("human_symbol", "mouse_symbol", "mouse_ensembl"), all.x = TRUE
)
p8_cons[, down_in_all_5 := n_down == 5L & n_zero == 0L]
p8_cons[, consistently_downregulated := down_in_all_5]
p8_cons[, sig_down_in_ge3 := n_conditions_significant_down >= 3L]
p8_cons[, sig_up_in_any := n_conditions_significant_up >= 1L]
setorder(p8_cons, -n_down, median_lfc)
fwrite(p8_cons, file.path(outdir, "gse131364_ko_p8_consistency.csv"), na = "NA")

cat("\nP8 per-gene consistency across five conditions:\n")
cat("Tested orthologs:", nrow(p8_cons), "\n")
cat("Directionally down in all 5 conditions:", sum(p8_cons$down_in_all_5), "\n")
cat("Significant down in >=3 conditions:", sum(p8_cons$sig_down_in_ge3), "\n")
cat("Significant up in any condition:", sum(p8_cons$sig_up_in_any), "\n")
cat("The", nrow(p8_cons), "P8 orthologs ordered by number of down conditions (top/bottom):\n")
print(p8_cons[order(-n_down, median_lfc), .(
  human_symbol, mouse_symbol, lfc_Control, lfc_LPS, lfc_IL10, lfc_IL4, lfc_IFG,
  n_down, n_up, n_sig_down, n_sig_up, median_lfc, down_in_all_5
)], digits = 2, nrows = 60)

# ------------------------------------------------------------
# 8. Condition-level summaries and Hif1a control
# ------------------------------------------------------------
condition_summary <- rbindlist(lapply(conditions, function(cond) {
  d <- deseq[[cond]][baseMean > 0 & !is.na(log2FoldChange)]
  p8 <- p8_genes[condition == cond & tested == TRUE]
  h <- deseq[[cond]][gene == "HIF1A"]
  data.table(
    condition = cond,
    n_rows_full_table = nrow(deseq[[cond]]),
    n_tested_background = nrow(d),
    n_background_down = sum(d$log2FoldChange < 0),
    n_background_up = sum(d$log2FoldChange > 0),
    median_background_lfc = stats::median(d$log2FoldChange),
    P8_n_tested = nrow(p8),
    P8_n_down = sum(p8$log2FoldChange < 0),
    P8_n_up = sum(p8$log2FoldChange > 0),
    P8_n_zero = sum(p8$log2FoldChange == 0),
    P8_n_sig_down = sum(!is.na(p8$padj) & p8$padj < 0.05 & p8$log2FoldChange < 0),
    P8_n_sig_up = sum(!is.na(p8$padj) & p8$padj < 0.05 & p8$log2FoldChange > 0),
    P8_median_lfc = stats::median(p8$log2FoldChange),
    Hif1a_log2FC = h$log2FoldChange[1],
    Hif1a_padj = h$padj[1]
  )
}))
fwrite(condition_summary, file.path(outdir, "gse131364_ko_condition_summary.csv"), na = "NA")
cat("\nCondition summary:\n")
print(condition_summary, digits = 3)

hif1a_control <- rbindlist(lapply(conditions, function(cond) {
  h <- deseq[[cond]][gene == "HIF1A"]
  data.table(
    condition = cond,
    ensembl = h$ensembl, gene = h$gene, baseMean = h$baseMean,
    log2FoldChange = h$log2FoldChange, lfcSE = h$lfcSE,
    pvalue = h$pvalue, padj = h$padj,
    sig_padj_0.05 = !is.na(h$padj) & h$padj < 0.05
  )
}))
fwrite(hif1a_control, file.path(outdir, "gse131364_ko_hif1a_control.csv"), na = "NA")
cat("\nHif1a itself (not part of any top-50 program; KO-vs-control):\n")
print(hif1a_control, digits = 3)

# ------------------------------------------------------------
# 9. Secondary ranked-list GSEA with fgsea
#    Rank metric 1: DESeq2 Wald statistic = log2FC / lfcSE
#    Rank metric 2: log2FoldChange (sensitivity)
#    Positive NES = set enriched among genes higher in KO.
# ------------------------------------------------------------
run_fgsea <- function(metric) {
  rbindlist(lapply(conditions, function(cond) {
    d <- deseq[[cond]][baseMean > 0 & !is.na(log2FoldChange)]
    if (metric == "Wald") {
      d <- d[!is.na(lfcSE) & lfcSE > 0 & !is.na(pvalue)]
      stats_vec <- d$log2FoldChange / d$lfcSE
    } else {
      stats_vec <- d$log2FoldChange
    }
    names(stats_vec) <- d$ensembl
    stats_vec <- sort(stats_vec, decreasing = TRUE)
    pathways <- lapply(setNames(programs, programs), function(prog) {
      unique(map_dt[program == prog & mouse_ensembl %in% names(stats_vec), mouse_ensembl])
    })
    set.seed(20261229)
    fg <- suppressWarnings(fgsea::fgsea(
      pathways = pathways, stats = stats_vec,
      minSize = 5, maxSize = 500, nPermSimple = 10000, eps = 0, nproc = 1
    ))
    fg <- as.data.table(fg)
    fg[, condition := cond]
    fg[, ranking_metric := metric]
    fg[, n_ranked := length(stats_vec)]
    fg
  }), fill = TRUE)
}

fgsea_all <- rbindlist(list(run_fgsea("Wald"), run_fgsea("log2FC")), fill = TRUE)
if ("leadingEdge" %in% names(fgsea_all)) {
  sym_lookup <- setNames(map_dt$mouse_symbol, map_dt$mouse_ensembl)
  fgsea_all[, leadingEdge_symbols := vapply(leadingEdge, function(z) {
    paste(unique(unname(sym_lookup[z])), collapse = ";")
  }, character(1))]
  fgsea_all[, leadingEdge := NULL]
}
fgsea_all[, padj_all_50 := stats::p.adjust(pval, method = "BH"), by = ranking_metric]
fgsea_all[, padj_within_program := stats::p.adjust(pval, method = "BH"), by = .(ranking_metric, pathway)]
setnames(fgsea_all, "padj", "padj_fgsea_within_condition")
fgsea_all[, pathway := factor(pathway, levels = prog_levels)]
fgsea_all[, condition := factor(condition, levels = cond_levels)]
setorder(fgsea_all, ranking_metric, pathway, condition)
fgsea_all <- fgsea_all[, .(
  ranking_metric, condition, program = pathway, size,
  ES, NES, pval, padj_fgsea_within_condition, padj_within_program,
  padj_all_50, n_ranked, leadingEdge_symbols
)]
fwrite(fgsea_all, file.path(outdir, "gse131364_ko_fgsea.csv"), na = "NA")
cat("\nfgsea P8 results (Wald ranking):\n")
print(fgsea_all[ranking_metric == "Wald" & program == "P8", .(
  condition, size, ES, NES, pval, padj_fgsea_within_condition,
  padj_within_program, padj_all_50
)], digits = 3)
cat("\nfgsea P8 results (log2FC ranking sensitivity):\n")
print(fgsea_all[ranking_metric == "log2FC" & program == "P8", .(
  condition, size, ES, NES, pval, padj_fgsea_within_condition,
  padj_within_program, padj_all_50
)], digits = 3)

# ------------------------------------------------------------
# 10. Validation checks and provenance
# ------------------------------------------------------------
old <- fread(file.path(tab_dir, "gse131364_deseq2_p8.csv"))
full_long <- rbindlist(lapply(conditions, function(cond) {
  d <- deseq[[cond]][, .(stimulation = cond, ensembl, gene, baseMean,
                         log2FoldChange, lfcSE, pvalue, padj)]
  d
}))
matched <- merge(old, full_long, by = c("stimulation", "ensembl"),
                 suffixes = c(".old", ".full"))
max_lfc_diff <- max(abs(matched$log2FoldChange.old - matched$log2FoldChange.full), na.rm = TRUE)
max_padj_diff <- max(abs(matched$padj.old - matched$padj.full), na.rm = TRUE)

checks <- data.table(
  check = c(
    "DESeq2 full tables present (5 conditions)",
    "Rows per full DESeq2 table",
    "Old restricted table rows",
    "Old restricted rows matched to full tables",
    "Max abs log2FC difference, old vs full",
    "Max abs padj difference, old vs full",
    "Tested background gene sets identical across conditions",
    "P8 mapped mouse orthologs present in DE table",
    "P8 orthologs tested (non-NA log2FC, baseMean > 0) per condition",
    "HIF1A in any top-50 program",
    "HIF1A itself log2FC direction (all five conditions)"
  ),
  value = c(
    "yes",
    paste(unique(vapply(deseq, nrow, integer(1))), collapse = ";"),
    nrow(old),
    nrow(matched),
    signif(max_lfc_diff, 3),
    signif(max_padj_diff, 3),
    as.character(tested_identical),
    sum(unique(map_dt[program == "P8", mouse_ensembl]) %in% deseq$LPS$ensembl),
    paste(conditions, vapply(conditions, function(cond) {
      sum(!is.na(p8_genes[condition == cond, log2FoldChange]))
    }, integer(1)), sep = "=", collapse = ", "),
    "no",
    paste(sprintf("%s=%+.2f", conditions, hif1a_control$log2FoldChange), collapse = ", ")
  ),
  pass = c(
    all(file.exists(file.path(tab_dir, paste0("gse131364_deseq2_full_", conditions, ".csv")))),
    all(vapply(deseq, nrow, integer(1)) == 48432L),
    nrow(old) == 115L,
    nrow(matched) == nrow(old),
    isTRUE(all.equal(max_lfc_diff, 0)),
    isTRUE(all.equal(max_padj_diff, 0)),
    isTRUE(tested_identical),
    all(unique(map_dt[program == "P8", mouse_ensembl]) %in% deseq$LPS$ensembl),
    all(vapply(conditions, function(cond) sum(!is.na(p8_genes[condition == cond, log2FoldChange])) == 48L, logical(1))),
    !any(vapply(program_genes, function(z) "HIF1A" %in% z, logical(1))),
    all(hif1a_control$log2FoldChange > 0)
  )
)
fwrite(checks, file.path(outdir, "gse131364_ko_validation_checks.csv"), na = "NA")
cat("\nValidation checks:\n")
print(checks)

inputs <- c(
  file.path(base, "program_genes_top50.csv"),
  file.path(tab_dir, paste0("gse131364_deseq2_full_", conditions, ".csv")),
  file.path(tab_dir, "gse131364_deseq2_p8.csv"),
  file.path(base, "R", "92_hif1a_ko_gse131364_counts.R"),
  file.path(base, "R", "93_hif1a_ko_gse131364_deseq2.R"),
  file.path(base, "GSE131364", "GSE131364_family.soft.gz")
)
inputs <- inputs[file.exists(inputs)]
input_md5 <- data.table(
  file = inputs,
  size_bytes = file.info(inputs)$size,
  md5 = unname(tools::md5sum(inputs))
)
fwrite(input_md5, file.path(outdir, "gse131364_ko_inputs_md5.csv"), na = "NA")

sink(file.path(outdir, "gse131364_ko_session_info.txt"))
cat("117_full_p8_ko_analysis.R\n")
cat("Run time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("R:", R.version.string, "\n")
cat("Platform:", R.version$platform, "\n\n")
cat("Key package versions:\n")
for (p in c("data.table", "babelgene", "org.Hs.eg.db", "org.Mm.eg.db",
            "AnnotationDbi", "fgsea")) {
  cat(sprintf("  %s %s\n", p, as.character(packageVersion(p))))
}
cat("\n--- sessionInfo() ---\n")
print(sessionInfo())
sink()

cat("\nAll outputs written with prefix gse131364_ko_ under:", outdir, "\n")
cat("Analysis complete.\n")
