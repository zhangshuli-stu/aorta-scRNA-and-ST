#!/usr/bin/env Rscript
# Fig1c, horizontal layout (as r5 dotplot_cns), with a shorter canvas than r5 (105 x 68 mm); colour bar shortened to fit.
# Same data and lineage definitions as fig1_lineages_r5.R, transitional variant.
# Usage: Rscript fig1c_horizontal.R <spatial_aorta root> <v2 dir> [width_mm] [height_mm]
args <- commandArgs(trailingOnly = TRUE)
top <- args[[1]]; v2 <- args[[2]]
w_mm <- if (length(args) >= 3) as.numeric(args[[3]]) else 105
h_mm <- if (length(args) >= 4) as.numeric(args[[4]]) else 40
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
f1c_h <- dotplot_cns(dd1) +
  guides(fill = guide_colourbar(title = "Scaled mean", barwidth = unit(1.5, "mm"), barheight = unit(10, "mm"), order = 1),
         size = guide_legend(override.aes = list(fill = "#7a7a7a", colour = "#7a7a7a"), order = 2)) +
  theme(legend.spacing.y = unit(1, "mm"), legend.box.spacing = unit(1.5, "mm"), legend.key.height = unit(2.4, "mm"),
        axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, face = "italic"),
        legend.justification = c(0, 1), legend.margin = margin(1, 0, 0, 0), plot.margin = margin(2, 2, 1, 2))
pdir <- file.path(v2, "figures/Fig1_MERSCOPE_panels")
save_fig(f1c_h, file.path(pdir, "Fig1c_marker_dotplot_horizontal"), w_mm, h_mm)
