#!/usr/bin/env Rscript
# v2: writes Fig1c_marker_dotplot_vertical (new name; Fig1c_marker_dotplot is left as is).
# Fig1c, vertical layout: genes on y (top to bottom in published order), lineages on x.
# Larger text (base 8 pt vs 6 pt) on a smaller canvas than the horizontal r5 panel (105 x 68 mm).
# Same data and lineage definitions as fig1_lineages_r5.R, transitional variant.
# Usage: Rscript fig1c_vertical_v2.R <spatial_aorta root> <v2 dir> [width_mm] [height_mm]
args <- commandArgs(trailingOnly = TRUE)
top <- args[[1]]; v2 <- args[[2]]
w_mm <- if (length(args) >= 3) as.numeric(args[[3]]) else 62
h_mm <- if (length(args) >= 4) as.numeric(args[[4]]) else 88
sr <- file.path(top, "standardized_reanalysis")
source(file.path(v2, "scripts/fig_theme.R"))
suppressPackageStartupMessages({ library(Matrix); library(rhdf5) })
rd <- function(f) fread(cmd = if (grepl("gz$", f)) paste("gzip -dc", shQuote(f)) else paste("cat", shQuote(f)), data.table = TRUE)
read_h5 <- function(h5) {
  g <- as.vector(h5read(h5, "genes")); i <- as.vector(h5read(h5, "unit_ids"))
  sparseMatrix(i = h5read(h5, "indices"), p = h5read(h5, "indptr"), x = as.numeric(h5read(h5, "data")),
               dims = c(length(g), length(i)), dimnames = list(g, i), index1 = FALSE)
}
lognorm <- function(m) { dn <- dimnames(m); m <- m %*% Diagonal(x = 1e4 / pmax(colSums(m), 1)); m@x <- log1p(m@x); dimnames(m) <- dn; m }

mer <- rd(file.path(sr, "GSE241870/units_annotated.tsv.gz"))
lin_map <- c("VSMC / mural" = "SMC", "Fibroblast / ECM" = "Fibroblast", "Myeloid" = "Myeloid",
             "Endothelial" = "Endothelial", "Mixed / unresolved" = "Mixed mural–stromal")
mer <- mer[cluster_primary != "C11"]
mer[, lineage := lin_map[major_group]]
TRANS <- "Transitional mural-fibroblast"
mer[cluster_primary == "C06", lineage := TRANS]
lv <- c("SMC", TRANS, "Fibroblast", "Myeloid", "Endothelial")
mer[, lineage := factor(lineage, levels = lv)]
mc <- read_h5(file.path(sr, "input/GSE241870/counts_csc.h5"))
mc <- mc[, mer$unit_id]; mx <- lognorm(mc)

g1 <- c("MYH11", "CNN1", "CARMN", "NOTCH3", "PDGFRB", "NR4A3", "ADAMTS4", "CCDC80", "PODN", "SERPINF1", "PI16", "PECAM1", "VWF", "MS4A7", "FCER1G")
dd1 <- dot_data(mx, mc, as.character(mer$lineage), g1, levels = levels(mer$lineage))
# x-axis label: break the long transitional name over two lines
xlab_map <- setNames(lv, lv); xlab_map[TRANS] <- "Transitional\nmural-fibroblast"

BASE <- 8
f1c_v <- ggplot(dd1, aes(group, gene)) +
  geom_point(aes(size = pct * 100, fill = z), shape = 21, colour = "white", stroke = 0.2) +
  scale_fill_gradientn(colours = SEQ_NAVY, name = "Scaled\nmean", limits = c(-2.5, 2.5), oob = squish,
                       guide = guide_colourbar(barwidth = unit(2, "mm"), barheight = unit(16, "mm"), order = 1)) +
  scale_size_area(max_size = 4.2, name = "% detected", breaks = c(25, 50, 75, 100), limits = c(0, 100),
                  guide = guide_legend(override.aes = list(fill = "#7a7a7a", colour = "#7a7a7a"), order = 2)) +
  scale_x_discrete(limits = lv, labels = xlab_map) +
  scale_y_discrete(limits = rev(g1)) +
  labs(x = NULL, y = NULL) + theme_cns(base = BASE) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = BASE, lineheight = 0.9),
        axis.text.y = element_text(face = "italic", size = BASE),
        legend.title = element_text(size = BASE), legend.text = element_text(size = BASE - 0.5),
        legend.key.size = unit(3, "mm"), legend.spacing.y = unit(2, "mm"),
        axis.line = element_blank(), panel.border = element_rect(fill = NA, linewidth = 0.25, colour = INK),
        plot.margin = margin(2, 2, 2, 2))

pdir <- file.path(v2, "figures/Fig1_MERSCOPE_panels")
save_fig(f1c_v, file.path(pdir, "Fig1c_marker_dotplot_vertical"), w_mm, h_mm)
