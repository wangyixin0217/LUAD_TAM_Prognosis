# ============================================================
# 119_figure5_viper.R
# R-only single-panel Figure 5: VIPER-inferred transcription-factor
# activity difference (P8-high minus non-P8) for selected regulators.
# Reads the existing cell-level VIPER result table (no re-analysis).
# Input:  results/tables/viper_p8_tf_activity.csv (from 50_viper.R)
# Output: results/figures/Figure5.pdf + Figure5.png (written directly;
#         this figure is not assembled by figures/build_final_figures.py)
# Dependencies: ggplot2
# Run from the repository root after 50_viper.R.
# ============================================================
suppressPackageStartupMessages({ library(ggplot2) })
base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

res <- read.csv(file.path(tab_dir, "viper_p8_tf_activity.csv"), stringsAsFactors = FALSE)
key <- c("HIF1A", "EPAS1", "RELA", "ATF4", "SMAD3", "FOS", "JUN", "NFKB1",
         "STAT1", "STAT2", "IRF1", "IRF9", "SPI1")
missing <- setdiff(key, res$TF)
if (length(missing)) warning("TF(s) absent from viper_p8_tf_activity.csv: ", paste(missing, collapse = ", "))
d <- res[res$TF %in% key, c("TF", "diff", "Spearman_rho", "padj")]
d <- d[order(d$diff), ]
d$TF <- factor(d$TF, levels = d$TF)
d$dir <- factor(ifelse(d$diff > 0, "Higher in P8-high", "Lower in P8-high"),
                levels = c("Higher in P8-high", "Lower in P8-high"))
p <- ggplot(d, aes(x = diff, y = TF, fill = dir)) +
  geom_col(width = 0.68) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey35") +
  scale_fill_manual(values = c("Higher in P8-high" = "#B2182B",
                               "Lower in P8-high" = "#2166AC"), name = NULL) +
  labs(x = "VIPER activity difference (P8-high - non-P8)", y = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 8.5),
        axis.text.y = element_text(size = 9, face = "bold"),
        axis.title.x = element_text(size = 9.5),
        plot.margin = margin(6, 8, 6, 6))
ggsave(file.path(fig_dir, "Figure5.pdf"), p, width = 105, height = 125, units = "mm", device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure5.png"), p, width = 105, height = 125, units = "mm", dpi = 300)
cat("saved Figure5.pdf and Figure5.png to", fig_dir, "\n")
print(d)
