#!/usr/bin/env Rscript
# FigS1 single-section panels without the per-panel legend, plus one shared one-row cell-type legend.
# Panels are drawn exactly as in fig1_lineages_r5.R (transitional variant); the canvas loses the
# 19 mm that held the legend. Input: the *_cell_types.tsv files written by fig1_lineages_r5.R.
# Usage: Rscript figS1_panels_nolegend.R <v2 dir>
args <- commandArgs(trailingOnly = TRUE)
v2 <- args[[1]]
source(file.path(v2, "scripts/fig_theme.R"))
suppressPackageStartupMessages({ library(ggrastr); library(grid); library(gtable) })
pts <- function(...) rasterise(geom_point(...), dpi = 600, dev = "ragg")
sdir <- file.path(v2, "figures/FigS1_MERSCOPE_sections_panels")

TRANS <- "Transitional mural-fibroblast"
lv <- c("SMC", TRANS, "Fibroblast", "Myeloid", "Endothelial")
LIN_COL <- c(SMC = PAL5[["blue"]], Fibroblast = PAL5[["yellow"]], Myeloid = PAL5[["red"]], Endothelial = PAL5[["green"]])
LIN_COL[TRANS] <- PAL_TRANS; LIN_COL <- LIN_COL[lv]
donor_lab_mer <- c(Control_Male = "Control ♂", Control_Female = "Control ♀", TAA_Male1 = "TAA ♂ 1",
                   TAA_Male2 = "TAA ♂ 2", TAA_Female = "TAA ♀")

files <- sort(list.files(sdir, pattern = "^FigS1_[0-9]+_.*_cell_types\\.tsv$", full.names = TRUE))
for (tsv in files) {
  d <- fread(tsv)
  d[, lineage := factor(lineage, levels = lv)]
  lab <- donor_lab_mer[[unique(d$donor_id)]]
  rx <- diff(range(d$x)); ry <- diff(range(d$y)) * 1.09
  tw <- if (rx >= ry) 62 else 62 * rx / ry; th <- tw * ry / rx
  sb <- scale_bar(d, 500); sb[[2]]$aes_params$size <- 6.5 / .pt; sb[[2]]$aes_params$vjust <- 1.5
  p <- ggplot(d, aes(x, y)) + pts(aes(colour = lineage), size = 0.3, stroke = 0, shape = 16) + sb +
    scale_colour_manual(values = LIN_COL, drop = FALSE, guide = "none") +
    expand_limits(y = min(d$y) - 0.09 * diff(range(d$y))) +
    coord_equal(expand = FALSE, clip = "off") + theme_void_cns(base = 7) +
    labs(title = sprintf("%s, %s cells", lab, format(nrow(d), big.mark = ","))) +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(0, 0, 1.5, 0)),
          plot.margin = margin(2, 2, 2, 2))
  f <- sub("_cell_types\\.tsv$", "", basename(tsv))
  save_fig(p, file.path(sdir, f), max(tw, 62) + 3, th + 7)
}

# Shared legend: one row, 1.7 mm dot + 6.5 pt label per entry, spaced by the labels' real widths
# (text measured on a ragg device, the one the PNG is drawn with; the default pdf() device has no Arial metrics)
fs <- 6.5; dot_mm <- 1.7
ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 20, units = "mm", res = 600)
tw_mm <- sapply(lv, function(s) convertWidth(grobWidth(textGrob(s, gp = gpar(fontsize = fs, fontfamily = FONT))), "mm", valueOnly = TRUE))
invisible(dev.off())
gap_dot <- 1.2; gap_item <- 4; pad <- 1
x0 <- pad + cumsum(c(0, head(dot_mm + gap_dot + tw_mm + gap_item, -1)))
w <- pad + sum(dot_mm + gap_dot + tw_mm) + gap_item * (length(lv) - 1) + pad
h <- 4
gl <- do.call(gList, c(
  lapply(seq_along(lv), function(i) circleGrob(unit(x0[i] + dot_mm / 2, "mm"), unit(h / 2, "mm"), r = unit(dot_mm / 2, "mm"),
                                               gp = gpar(col = NA, fill = LIN_COL[[i]]))),
  lapply(seq_along(lv), function(i) textGrob(lv[i], unit(x0[i] + dot_mm + gap_dot, "mm"), unit(h / 2, "mm"), hjust = 0,
                                             gp = gpar(fontsize = fs, fontfamily = FONT, col = INK)))))
lp <- ggplot() + annotation_custom(grobTree(gl)) + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
# PDF as usual; PNG at 1200 dpi (the strip is only 4 mm tall, so 600 dpi looks soft when a viewer enlarges it)
save_pdf(lp, file.path(sdir, "FigS1_legend_cell_types.pdf"), w, h)
ggsave(file.path(sdir, "FigS1_legend_cell_types.png"), lp, width = w * MM, height = h * MM, dpi = 1200, device = ragg::agg_png, bg = "white")
message(sprintf("legend %.1f x %.1f mm", w, h))
