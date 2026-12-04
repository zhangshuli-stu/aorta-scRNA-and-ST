#!/usr/bin/env Rscript
# Stand-alone one-column cell-type legends (one_col() also takes ncol for a multi-column layout) for the CT section maps (06_figures_celltype_maps.R):
#   MERSCOPE: 13 atlas types + Not assigned;  Visium: 13 atlas types (full mode, every spot has a type)
# Same colours, order and text size (7 pt) as the map legends. Drawn with grid so the size is exact.
# Writes <map dir>/{MERSCOPE,Visium}_legend_cell_types.{pdf,png} for the unmerged and VSMC-merged folders.
# Usage: Rscript 07_legends_celltype.R <spatial_aorta root> <asv1 dir>
args <- commandArgs(trailingOnly = TRUE)
top <- args[[1]]; asv <- args[[2]]
source(file.path(top, "standardized_reanalysis/paper_cluster_audit_v2/scripts/fig_theme.R"))
suppressPackageStartupMessages(library(grid))
CT_COL <- c("VSMC and Mesenchymal" = "#E5D2DD", "Macrophage" = "#53A85F", "Monocyte and Neutrophil" = "#F1BB72",
            "T cell" = "#F3B1A0", "Endothelial" = "#D6E7A3", "NK cell" = "#57C3F3", "Fibroblast" = "#476D87",
            "Fibro_like macro" = "#E95C59", "VSMC" = "#E59CC4", "Neuronal cell" = "#AB3282", "Mast cell" = "#23452F",
            "B cell" = "#BD956A", "Pericyte" = "#8C549C")
NA_COL <- c("Not assigned" = "#D9D9D9")
FS <- 7; DOT <- 2.2; ROW <- 3.6; GAP <- 1.4; PAD <- 1   # pt, mm

one_col <- function(cols, f, ncol = 1) {
  lab <- names(cols); n <- length(lab); nr <- ceiling(n / ncol)
  ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 20, units = "mm", res = 600)
  tws <- sapply(lab, function(s) convertWidth(grobWidth(textGrob(s, gp = gpar(fontsize = FS, fontfamily = FONT))), "mm", valueOnly = TRUE))
  invisible(dev.off())
  ci <- (seq_len(n) - 1) %/% nr + 1; ri <- (seq_len(n) - 1) %% nr + 1   # column-major
  cw <- sapply(seq_len(ncol), function(k) DOT + GAP + max(tws[ci == k]))  # column widths
  COLGAP <- 3
  x0 <- PAD + c(0, cumsum(cw + COLGAP))[ci]
  w <- PAD + sum(cw) + COLGAP * (ncol - 1) + PAD; h <- PAD * 2 + ROW * nr
  y <- h - PAD - ROW * (ri - 0.5)
  gl <- do.call(gList, c(
    lapply(seq_len(n), function(i) circleGrob(unit(x0[i] + DOT / 2, "mm"), unit(y[i], "mm"), r = unit(DOT / 2, "mm"),
                                              gp = gpar(col = NA, fill = cols[[i]]))),
    lapply(seq_len(n), function(i) textGrob(lab[i], unit(x0[i] + DOT + GAP, "mm"), unit(y[i], "mm"), hjust = 0,
                                            gp = gpar(fontsize = FS, fontfamily = FONT, col = INK)))))
  p <- ggplot() + annotation_custom(grobTree(gl)) + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  save_pdf(p, paste0(f, ".pdf"), w, h)
  ggsave(paste0(f, ".png"), p, width = w * MM, height = h * MM, dpi = 1200, device = ragg::agg_png, bg = "white")
  message(sprintf("saved %s (%.1f x %.1f mm)", f, w, h))
}
for (merged in c(FALSE, TRUE)) {
  cc <- if (merged) CT_COL[names(CT_COL) != "VSMC and Mesenchymal"] else CT_COL
  d <- file.path(asv, "figures", if (merged) "CT_section_maps_VSMC_merged" else "CT_section_maps")
  one_col(c(cc, NA_COL), file.path(d, "MERSCOPE_legend_cell_types"))
  one_col(cc, file.path(d, "Visium_legend_cell_types"))
}
message("done")
