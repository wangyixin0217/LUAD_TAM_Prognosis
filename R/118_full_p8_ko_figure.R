# ============================================================
# 118_full_p8_ko_figure.R
# R-only figure for the full P8 top-50 ortholog analysis in the mouse
# Hif1a-knockout BMDM dataset GSE131364 (final Figure S21).
# Reads the gse131364_ko_* outputs of 117_full_p8_ko_analysis.R and the
# full DESeq2 tables (read-only), then writes FigureS21.pdf/.png directly.
# Output: results/figures/FigureS21.pdf + FigureS21.png
# Dependencies: data.table, ggplot2, patchwork, scales
# Run from the repository root after 117.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

base <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
outdir <- tab_dir

conditions <- c("Control", "LPS", "IL10", "IL4", "IFG")
programs <- paste0("P", 1:10)

prog <- fread(file.path(outdir, "gse131364_ko_program_stats.csv"))
p8g <- fread(file.path(outdir, "gse131364_ko_p8_genes.csv"))
p8c <- fread(file.path(outdir, "gse131364_ko_p8_consistency.csv"))
ms <- fread(file.path(outdir, "gse131364_ko_mapping_summary.csv"))

ms_p8 <- ms[program == "P8"]
n_mapped <- ms_p8$n_human_mapped[1]
n_unmapped <- ms_p8$n_human_unmapped[1]
n_human <- ms_p8$n_human_genes[1]
unmapped_genes <- strsplit(ms_p8$unmapped_human_genes[1], ";", fixed = TRUE)[[1]]
n_tested <- nrow(p8c)
n_not_down5 <- sum(!p8c$down_in_all_5)

prog[, condition := factor(condition, levels = conditions)]
prog[, program := factor(program, levels = programs)]
p8g[, condition := factor(condition, levels = conditions)]

# ------------------------------------------------------------
# Panel A: tested background vs P8 log2FC distributions
# ------------------------------------------------------------
bg <- rbindlist(lapply(conditions, function(cond) {
  d <- fread(file.path(tab_dir, paste0("gse131364_deseq2_full_", cond, ".csv")))
  data.table(
    condition = cond,
    log2FC = d[["log2FoldChange"]][d[["baseMean"]] > 0 & !is.na(d[["log2FoldChange"]])]
  )
}))
bg[, condition := factor(condition, levels = conditions)]
bg[, group := "Tested background"]

p8_plot <- p8g[tested == TRUE, .(
  condition, log2FC = log2FoldChange, padj
)][, group := "P8 top-50 orthologs"][, status := fifelse(
  !is.na(padj) & padj < 0.05 & log2FC < 0, "FDR < 0.05 down",
  fifelse(!is.na(padj) & padj < 0.05 & log2FC > 0, "FDR < 0.05 up", "not significant")
)][, status := factor(status, levels = c("FDR < 0.05 down", "not significant", "FDR < 0.05 up"))]

plot_dt <- rbind(
  bg[, .(condition, log2FC, group)],
  p8_plot[, .(condition, log2FC, group)]
)
plot_dt[, group := factor(group, levels = c("Tested background", "P8 top-50 orthologs"))]

p8_lab <- prog[program == "P8", .(
  condition,
  label = sprintf("p = %.2g\nq = %.2g", p_two_sided, padj_all_50)
)]

set.seed(22)
pA <- ggplot() +
  geom_boxplot(
    data = plot_dt,
    aes(x = group, y = log2FC, fill = group),
    width = 0.62, outlier.shape = NA, alpha = 0.55, colour = "grey35", linewidth = 0.3
  ) +
  geom_jitter(
    data = p8_plot,
    aes(x = 2, y = log2FC, colour = status),
    width = 0.16, height = 0, size = 1.05, alpha = 0.85
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_text(
    data = p8_lab,
    aes(x = 1.5, y = 2.72, label = label),
    size = 2.55, lineheight = 0.9, vjust = 1
  ) +
  facet_wrap(~ condition, nrow = 1) +
  scale_fill_manual(values = c("Tested background" = "grey75", "P8 top-50 orthologs" = "#F4A582"), name = NULL) +
  scale_colour_manual(values = c(
    "FDR < 0.05 down" = "#2166AC",
    "not significant" = "grey55",
    "FDR < 0.05 up" = "#B2182B"
  ), name = "P8 orthologs", drop = FALSE) +
  coord_cartesian(ylim = c(-3.7, 2.85)) +
  labs(
    title = "A  P8 log2FC distribution versus all tested background genes",
    x = NULL, y = "KO vs control log2 fold change",
    caption = "Boxes: median and IQR. P8 points show each ortholog. p = two-sided Wilcoxon rank-sum;\nq = BH across all 50 program x condition tests."
  ) +
  theme_bw(base_size = 9.5) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "grey95", colour = "grey70"),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.margin = margin(0, 0, 0, 0),
    plot.caption = element_text(size = 7.2, hjust = 0),
    plot.title = element_text(face = "bold", size = 11)
  ) +
  guides(
    fill = guide_legend(order = 1, override.aes = list(alpha = 0.6)),
    colour = guide_legend(order = 2, override.aes = list(size = 2))
  )

# ------------------------------------------------------------
# Panel B: program-level median log2FC across all ten programs
# ------------------------------------------------------------
prog_plot <- copy(prog)
prog_plot[, lab := sprintf("%.2f%s", median_lfc, fifelse(padj_all_50 < 0.05, "*", ""))]
prog_plot[, program_y := factor(program, levels = rev(programs))]

p8_y <- which(rev(programs) == "P8")

pB <- ggplot(prog_plot, aes(x = condition, y = program_y, fill = median_lfc)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab), size = 2.55, colour = "grey10") +
  annotate(
    "rect",
    xmin = 0.5, xmax = length(conditions) + 0.5,
    ymin = p8_y - 0.5, ymax = p8_y + 0.5,
    fill = NA, colour = "black", linewidth = 0.75
  ) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-0.32, 0.32), oob = squish,
    name = "median\nlog2FC"
  ) +
  scale_x_discrete(expand = expansion(add = 0.55)) +
  scale_y_discrete(expand = expansion(add = 0.55)) +
  labs(
    title = "B  Median program log2FC (all ten programs)",
    x = NULL, y = NULL,
    caption = "Cell labels: median log2FC; * BH q < 0.05 across 50 tests. Boxed row = P8."
  ) +
  theme_bw(base_size = 9.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1),
    axis.text.y = element_text(face = "bold"),
    plot.caption = element_text(size = 7.2, hjust = 0),
    plot.title = element_text(face = "bold", size = 11),
    legend.position = "right"
  )

# ------------------------------------------------------------
# Panel C: gene-level heatmap of the 48 tested P8 orthologs
# ------------------------------------------------------------
p8_order <- p8c[order(median_lfc), human_symbol]
gene_lab <- setNames(
  sprintf("%s (%s)", p8c$human_symbol, p8c$mouse_symbol),
  p8c$human_symbol
)
p8g[, gene_lab := factor(gene_lab[human_symbol], levels = rev(gene_lab[p8_order]))]
p8_sig <- p8g[tested == TRUE & !is.na(padj) & padj < 0.05]

pC <- ggplot(p8g[tested == TRUE], aes(x = condition, y = gene_lab, fill = log2FoldChange)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_point(
    data = p8_sig,
    aes(x = condition, y = gene_lab),
    inherit.aes = FALSE, shape = 16, size = 0.62, colour = "black"
  ) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-2.5, 2.5), oob = squish,
    name = "gene\nlog2FC"
  ) +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  labs(
    title = "C  P8 top-50 orthologs: gene-level KO vs control log2FC",
    subtitle = "Rows are ordered by median log2FC across the five conditions; human symbol (mouse ortholog).",
    x = NULL, y = NULL,
    caption = sprintf("Black dots: DESeq2 padj < 0.05. %d/%d human P8 genes mapped to mouse orthologs and tested;\n%s had no babelgene mouse ortholog.",
                      n_mapped, n_human, paste(unmapped_genes, collapse = " and "))
  ) +
  theme_bw(base_size = 9.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1),
    axis.text.y = element_text(size = 6.2),
    plot.caption = element_text(size = 7.2, hjust = 0),
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8),
    legend.position = "right"
  )

# ------------------------------------------------------------
# Assemble and save
# ------------------------------------------------------------
fig <- (pA / (pB | pC)) +
  plot_layout(heights = c(1, 2.35), widths = c(1, 1.35)) +
  plot_annotation(
    title = "GSE131364 Hif1a-KO BMDMs do not show a global collapse of the P8 top-50 program",
    subtitle = sprintf("Only LPS stimulation shows a significant, modest downward shift; %d/%d P8 orthologs are not down in all five conditions.",
                       n_not_down5, n_tested),
    caption = paste(
      "Mouse bone-marrow-derived macrophages (Lyz2Cre control vs Lyz2Cre:Hif1a fl/fl; n = 3/group; 18 h stimulation; GEO GSE131364).",
      sprintf("Negative log2FC = lower in Hif1a KO. Orthologs via babelgene (%d/%d P8 genes mapped).",
              n_mapped, n_human),
      "This is a cross-species, non-tumor, Hif1a-KO context, not a direct P8 perturbation.",
      sep = "\n"
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      plot.caption = element_text(size = 8, hjust = 0)
    )
  ) &
  theme(plot.background = element_rect(fill = "white", colour = NA))

ggsave(
  file.path(fig_dir, "FigureS21.pdf"), fig,
  width = 14, height = 15.2, units = "in", device = "pdf", limitsize = FALSE
)
ggsave(
  file.path(fig_dir, "FigureS21.png"), fig,
  width = 14, height = 15.2, units = "in", dpi = 300, device = "png",
  bg = "white", limitsize = FALSE
)
cat("Wrote FigureS21.pdf and FigureS21.png\n")
