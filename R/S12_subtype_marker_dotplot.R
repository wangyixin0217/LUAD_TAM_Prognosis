# ============================================================
# S12_subtype_marker_dotplot.R  （本地）
# Fig S12：巨噬亚型 marker 点图（DotPlot）
# 目的：展示 11 个巨噬亚型的命名 marker 基因表达，证明亚型注释可信。
#   每个亚型的名字即其特征 marker（如 Mφ_FOLR2 → FOLR2）。
# 输入：project root/GSE243013_LUAD_TAM_clustered.rds
# 输出：results/figures/subtype_marker_dotplot.pdf
# 运行：本地 RStudio（加载 552MB Seurat 对象，~1 分钟）
# ============================================================

suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

base    <- "."
fig_dir <- file.path(base, "results", "figures")
source(file.path("R", "theme_tam.R"))
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

so <- readRDS("./GSE243013_LUAD_TAM_clustered.rds")

# ---- 11 个巨噬亚型的命名 marker 基因 ----
markers <- c("CXCL10","CXCL2","DNAJB1","FCGR3A","FOLR2","ISG15",
             "MARCO","MKI67","MMP9","S100A10","VCAN")

# ---- 诊断：group.by 列 + marker 是否在对象里 ----
cat("sub_cell_type 类别:", paste(sort(unique(as.character(so$sub_cell_type))),
    collapse = ", "), "\n")
miss <- setdiff(markers, rownames(so))
if (length(miss)) cat("【缺 marker 基因】", paste(miss, collapse = ", "), "\n")
markers <- markers[markers %in% rownames(so)]

# ---- DotPlot：X=亚型，Y=marker 基因，色=平均表达，点大小=表达比例 ----
p <- DotPlot(so, features = markers, group.by = "sub_cell_type", assay = "RNA") +
  coord_flip() +
  scale_color_gradient(low = "#F7F7F7", high = "#B2182B", name = "Avg expr") +
  labs(x = NULL, y = NULL) +
  theme_tam() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        panel.grid = element_blank())

ggsave(file.path(fig_dir, "subtype_marker_dotplot.pdf"), p,
       width = 180, height = 150, units = "mm", device = cairo_pdf, bg = "white")

cat("已保存 results/figures/subtype_marker_dotplot.pdf\n")
