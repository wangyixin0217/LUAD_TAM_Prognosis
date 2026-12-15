# theme_tam.R —— TAM 论文统一 ggplot2 主题（无衬线 + 白底 + 矢量 PDF）
# 用途：所有正文图统一视觉风格 + 保证期刊排版后字号可读。
# 用法：source("theme_tam.R"); p + theme_tam()
#
# 规范（2026-11-29 矢量 PDF 版定）：
#   - 无衬线字体（theme_classic 默认，不用 serif）
#   - base_size = 10 → axis.text=9 / axis.title=10 / legend.text=8 / legend.title=9
#     （满足 MDPI 最终字号 8–9pt 建议；矢量 PDF 下源图尺寸=最终面板尺寸，字号 1:1 不缩放）
#   - 白底、无网格线、黑色轴线
#   - 源图 PDF 尺寸：半栏 90mm / 双栏 180mm（直接对接 MDPI 栏宽）

theme_tam <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title    = element_text(size = base_size, face = "bold", hjust = 0.5,
                                   margin = ggplot2::margin(b = 4)),
      plot.subtitle = element_text(size = base_size - 1, hjust = 0.5,
                                   color = "grey25", margin = ggplot2::margin(b = 3)),
      axis.title    = element_text(size = base_size),
      axis.text     = element_text(size = base_size - 1, color = "black"),
      axis.line     = element_line(color = "black", linewidth = 0.5),
      axis.ticks    = element_line(color = "black", linewidth = 0.5),
      axis.ticks.length = grid::unit(-2.5, "pt"),
      legend.title  = element_text(size = base_size - 1),
      legend.text   = element_text(size = base_size - 2),
      legend.key.size = grid::unit(0.5, "cm"),
      strip.text    = element_text(size = base_size - 1),
      panel.grid    = element_blank()
    )
}

# 统一保存矢量 PDF：默认半栏 90mm；双栏图用 width = 180
ggsave_tam <- function(filename, plot = ggplot2::last_plot(),
                       width = 90, height = 70) {
  ggplot2::ggsave(filename, plot, width = width, height = height,
                  units = "mm", device = grDevices::cairo_pdf, bg = "white")
}
