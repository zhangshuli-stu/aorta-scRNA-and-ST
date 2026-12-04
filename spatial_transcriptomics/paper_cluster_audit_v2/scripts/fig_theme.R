# Shared publication style for paper_cluster_audit_v2 figures.
# Journal conventions (Nature/Cell/Science): Arial, 5-7 pt text, 0.25-0.5 pt lines,
# 89 mm (single) or 183 mm (double) column width, vector PDF with embedded fonts + 600 dpi PNG.
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table); library(scales); library(ggrepel)
})
FONT <- "Arial"
MM <- 1 / 25.4
COL_SINGLE <- 89; COL_DOUBLE <- 183
pt <- 1 / .pt                    # ggplot linewidth is in mm; 1 pt = 0.3528 mm

# Categorical slots: the validated light-mode set that passes all-pairs CVD and
# normal-vision checks for scatter-type plots (validator/validate_palette.js --pairs all).
PAL5 <- c(blue = "#257de0", aqua = "#00b894", yellow = "#f2a600", green = "#008a17", red = "#ec4647")
# Shared cell-type colours across all figures (MERSCOPE and Visium):
#   SMC blue, Fibroblast yellow, Endothelial green, Myeloid/Immune red, Adipose/nerve grey,
#   Transitional mural-fibroblast and SMC3-like purple (C06 is mostly SMC3-like), SMC4-like navy.
# Purple passes validate_palette.js --pairs all with the four PAL5 hues above (light mode).
PAL_TRANS <- "#9b59b6"
SMC4_COL <- "#0e3d7e"
GREY_OTHER <- "#b8b8b8"          # "mixed / other" - neutral, never a series hue
GREY_BG <- "#e6e6e6"             # background cells in highlight maps
INK <- "#191919"; INK2 <- "#666666"
SEQ_BLUE <- c("#f4f8fd", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")
# Expression / weight ramp: near-white -> muted navy (darker and greyer than the
# blue SMC class, so dot plots and heatmaps do not read as that class).
SEQ_NAVY <- c("#f3f4f8", "#dfe3f0", "#c3cbe4", "#9eabd2", "#7488bd", "#4f68a8", "#2f4c94", "#1c3a80")
GROUP_COL <- c(HC = "#7a7a7a", Control = "#7a7a7a", MFS = "#257de0", sTAA = "#ec4647", TAA = "#ec4647")

theme_cns <- function(base = 6) {
  theme_classic(base_size = base, base_family = FONT) %+replace%
    theme(
      text = element_text(colour = INK, family = FONT, size = base),
      axis.text = element_text(colour = INK, size = base - 0.5),
      axis.title = element_text(size = base),
      axis.line = element_line(linewidth = 0.25, colour = INK),
      axis.ticks = element_line(linewidth = 0.25, colour = INK),
      axis.ticks.length = unit(0.8, "mm"),
      legend.title = element_text(size = base, face = "plain"),
      legend.text = element_text(size = base - 0.5),
      legend.key.size = unit(2.5, "mm"),
      legend.background = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = base, face = "plain", margin = margin(1, 0, 1, 0)),
      plot.title = element_text(size = base + 1, face = "bold", hjust = 0, margin = margin(0, 0, 2, 0)),
      plot.tag = element_text(size = 8, face = "bold", family = FONT),
      panel.background = element_blank(), plot.background = element_blank(),
      plot.margin = margin(2, 2, 2, 2)
    )
}
theme_void_cns <- function(base = 6) {
  theme_void(base_size = base, base_family = FONT) %+replace%
    theme(text = element_text(colour = INK, family = FONT, size = base),
          legend.text = element_text(size = base - 0.5), legend.key.size = unit(2.5, "mm"),
          strip.text = element_text(size = base, margin = margin(1, 0, 1, 0)),
          plot.title = element_text(size = base + 1, face = "bold", hjust = 0, margin = margin(0, 0, 2, 0)),
          plot.tag = element_text(size = 8, face = "bold", family = FONT),
          plot.margin = margin(2, 2, 6, 6))
}
# UMAP axes as a short arrow stub instead of a full frame (common in CNS figures)
umap_axes <- function(df, x = "UMAP1", y = "UMAP2", ratio = 1, offset = 0, text_size = 5) {
  # Arms print at equal length. ratio must match coord_fixed(ratio) (1 = coord_equal):
  # one y unit then prints as long as `ratio` x units, so the y arm is dx / ratio.
  # offset (fraction of each axis range) moves the corner down-left, clear of the points
  x0 <- min(df[[x]]) - offset * diff(range(df[[x]])); y0 <- min(df[[y]]) - offset * diff(range(df[[y]]))
  dx <- 0.2 * min(diff(range(df[[x]])), ratio * diff(range(df[[y]])))
  dy <- dx / ratio
  list(
    annotate("segment", x = x0, xend = x0 + dx, y = y0, yend = y0, linewidth = 0.25,
             arrow = arrow(length = unit(0.8, "mm"), type = "closed")),
    annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + dy, linewidth = 0.25,
             arrow = arrow(length = unit(0.8, "mm"), type = "closed")),
    annotate("text", x = x0 + dx / 2, y = y0, label = "UMAP1", vjust = 1.4, size = text_size / .pt, family = FONT),
    expand_limits(y = y0 - dy * 0.35, x = x0 - dx * 0.25),
    annotate("text", x = x0, y = y0 + dy / 2, label = "UMAP2", angle = 90, vjust = -0.8, size = text_size / .pt, family = FONT)
  )
}
scale_bar <- function(df, um = 500, x = "x", y = "y", label = NULL) {
  xr <- range(df[[x]]); yr <- range(df[[y]])
  x1 <- xr[2] - 0.03 * diff(xr); x0 <- x1 - um
  y0 <- yr[1] - 0.03 * diff(yr)
  list(annotate("segment", x = x0, xend = x1, y = y0, yend = y0, linewidth = 0.5, colour = INK),
       annotate("text", x = (x0 + x1) / 2, y = y0, label = if (is.null(label)) paste0(um, " µm") else label,
                vjust = -0.6, size = 5 / .pt, family = FONT))
}
# PDF text: drawn with showtext from the Arial font files, so glyph widths and spacing match the PNG exactly.
# (grDevices::cairo_pdf lays text out through Pango, which rounds glyph positions -> uneven letter spacing
# at 6-8 pt; Cairo::CairoPDF rounds advances at 72 dpi -> text ~8% too wide.) Text in the PDF becomes outlines.
pdf_text_fonts <- function() {
  fd <- "/home/data/t080553/.fonts"
  if (!("Arial" %in% sysfonts::font_families()))
    sysfonts::font_add("Arial", regular = file.path(fd, "Arial.TTF"), bold = file.path(fd, "Arialbd.TTF"),
                       italic = file.path(fd, "Ariali.TTF"), bolditalic = file.path(fd, "Arialbi.TTF"))
}
save_pdf <- function(p, file, w_mm, h_mm) {
  pdf_text_fonts()
  grDevices::cairo_pdf(file, width = w_mm * MM, height = h_mm * MM)
  showtext::showtext_begin()
  on.exit({ showtext::showtext_end(); grDevices::dev.off() }, add = TRUE)
  if (inherits(p, "ggplot") || inherits(p, "patchwork")) print(p) else grid::grid.draw(p)
  invisible(file)
}
# Optional switches for re-rendering existing figures:
#   SAVE_FIG_ONLY=<regex>  write only figures whose file name matches (others are skipped)
#   SAVE_FIG_PDF_ONLY=1    write the PDF and leave the PNG untouched
save_fig <- function(p, file, w_mm, h_mm) {
  only <- Sys.getenv("SAVE_FIG_ONLY")
  if (nzchar(only) && !grepl(only, basename(file))) { message("skipped ", file); return(invisible(NULL)) }
  save_pdf(p, paste0(file, ".pdf"), w_mm, h_mm)
  if (Sys.getenv("SAVE_FIG_PDF_ONLY") != "1")
    ggsave(paste0(file, ".png"), p, width = w_mm * MM, height = h_mm * MM, dpi = 600, device = ragg::agg_png, bg = "white")
  message("saved ", file)
}
# Dot plot: colour = scaled mean expression (sequential blue), size = fraction detected
dotplot_cns <- function(d, xlab = NULL, ylab = NULL) {
  ggplot(d, aes(gene, group)) +
    geom_point(aes(size = pct * 100, fill = z), shape = 21, colour = "white", stroke = 0.15) +
    scale_fill_gradientn(colours = SEQ_NAVY, name = "Scaled\nmean", limits = c(-2.5, 2.5), oob = squish,
                         guide = guide_colourbar(barwidth = unit(1.5, "mm"), barheight = unit(14, "mm"))) +
    scale_size_area(max_size = 3.2, name = "% detected", breaks = c(25, 50, 75, 100), limits = c(0, 100),
                    guide = guide_legend(override.aes = list(fill = "#7a7a7a", colour = "#7a7a7a"))) +
    labs(x = xlab, y = ylab) + theme_cns() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          axis.line = element_blank(), panel.border = element_rect(fill = NA, linewidth = 0.25, colour = INK))
}
# Summarise genes x cells (log-normalised sparse) by group -> mean, pct, z-scored across groups
dot_data <- function(X, counts, group, genes, levels = NULL) {
  genes <- intersect(genes, rownames(X))
  g <- factor(group, levels = if (is.null(levels)) sort(unique(group)) else levels)
  res <- rbindlist(lapply(levels(g), function(k) {
    i <- which(g == k)
    data.table(group = k, gene = genes,
               mean = Matrix::rowMeans(X[genes, i, drop = FALSE]),
               pct = Matrix::rowMeans(counts[genes, i, drop = FALSE] > 0))
  }))
  res[, z := (mean - mean(mean)) / ifelse(sd(mean) > 0, sd(mean), 1), by = gene]
  res[, gene := factor(gene, levels = genes)]
  res[, group := factor(group, levels = rev(levels(g)))]
  res
}
