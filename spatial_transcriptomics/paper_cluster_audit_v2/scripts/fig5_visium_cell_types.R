#!/usr/bin/env Rscript
# Fig5: Visium (GSE352523) cell-type / niche annotation in the same layout as Fig1_MERSCOPE:
#   UMAP labelled by annotation, one representative section, marker dot plot, composition by section.
# MYH11 is absent from the GSE352523 matrix, so TAGLN stands in as the second SMC marker.
# Annotation = the 11 RPCA clusters grouped into 5 classes (contractile R03/R08 and synthetic R02 merged as SMC) (see rpca_cluster_annotation_v2.tsv).
# Visium spots (55 um) hold several cells, so a class names the dominant program of the spot.
# Low-depth clusters R00/R09 are assigned to SMC (highest scRNA reference weight: mural 0.60/0.59).
# Colours shared with Fig1_MERSCOPE: SMC blue, fibroblast yellow, endothelial green, myeloid/immune red,
# adipose/nerve grey. Older note:
# immune red, yellow for the remaining minor class, grey for low-information.
# Usage: Rscript fig5_visium_cell_types.R <spatial_aorta root> <v2 dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
top <- args[[1]]; v2 <- args[[2]]
sr <- file.path(top, "standardized_reanalysis")
source(file.path(v2, "scripts/fig_theme.R"))
suppressPackageStartupMessages({ library(Matrix); library(rhdf5); library(ggrastr) })
figdir <- file.path(v2, "figures")
rd <- function(f) fread(cmd = if (grepl("gz$", f)) paste("gzip -dc", shQuote(f)) else paste("cat", shQuote(f)), data.table = TRUE)
read_h5 <- function(h5) {
  g <- as.vector(h5read(h5, "genes")); i <- as.vector(h5read(h5, "unit_ids"))
  sparseMatrix(i = h5read(h5, "indices"), p = h5read(h5, "indptr"), x = as.numeric(h5read(h5, "data")),
               dims = c(length(g), length(i)), dimnames = list(g, i), index1 = FALSE)
}
lognorm <- function(m) { dn <- dimnames(m); m <- m %*% Diagonal(x = 1e4 / pmax(colSums(m), 1)); m@x <- log1p(m@x); dimnames(m) <- dn; m }
pts <- function(...) rasterise(geom_point(...), dpi = 600, dev = "ragg")

vd <- file.path(v2, "visium_rpca_integrated")
vis <- rd(file.path(vd, "rpca_assignments.tsv.gz"))
type_of <- c(R03 = "SMC", R08 = "SMC", R02 = "SMC",
             R01 = "Fibroblast", R07 = "Fibroblast", R04 = "Immune", R05 = "Immune",
             R06 = "Adipose / nerve", R10 = "Adipose / nerve", R00 = "SMC", R09 = "SMC")
TYPE_COL <- c("SMC" = PAL5[["blue"]], "Fibroblast" = PAL5[["yellow"]],
              "Immune" = PAL5[["red"]], "Adipose / nerve" = GREY_OTHER)
vis[, ctype := factor(type_of[rpca_cluster], levels = names(TYPE_COL))]
stopifnot(!anyNA(vis$ctype))
meta_v <- rd(file.path(v2, "metadata/GSE352523_sample_metadata_v2.tsv"))
vis <- merge(vis, meta_v[, .(sample_id, library_name, group_paper)], by = "sample_id")
vis[, group_paper := factor(group_paper, levels = c("HC", "MFS", "sTAA"))]
vis[, section := paste0(group_paper, " · ", library_name)]
vis[, section := factor(section, levels = unique(vis[order(group_paper, library_name)]$section))]

# a: UMAP labelled by class
set.seed(3); vis_sh <- vis[sample(.N)]
# label at the largest cluster of each class (a class can span separate UMAP islands)
# SMC is labelled on its core, not on the low-depth arm (R00/R09)
big <- vis[!rpca_cluster %in% c("R00", "R09"), .N, by = .(ctype, rpca_cluster)][order(-N)][, .SD[1], by = ctype]
lab <- vis[big, on = .(ctype, rpca_cluster), .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = .EACHI][, .(ctype, UMAP1, UMAP2)]
fa_base <- ggplot(vis_sh, aes(UMAP1, UMAP2)) + pts(aes(colour = ctype), size = 0.35, stroke = 0, shape = 16, alpha = 0.85) +
  geom_text_repel(data = lab, aes(label = ctype), size = 6 / .pt, family = FONT, colour = INK,
                  min.segment.length = 0, segment.size = 0.2, bg.color = "white", bg.r = 0.12, box.padding = 0.4, seed = 3) +
  scale_colour_manual(values = TYPE_COL, guide = "none") +
  theme_void_cns() + labs(title = sprintf("Visium, %s spots", format(nrow(vis), big.mark = ",")))
fa <- fa_base + umap_axes(vis) + coord_equal()
# narrower stand-alone version: y stretched so the UMAP prints about 1.15 : 1 (width : height)
r_narrow <- (diff(range(vis$UMAP1)) / diff(range(vis$UMAP2))) / 1.15
fa_narrow <- fa_base + umap_axes(vis, ratio = r_narrow, offset = 0.07) + coord_fixed(r_narrow)

# b: representative section = the diseased section with the smallest share of low-depth clusters R00/R09
lowf <- vis[group_paper != "HC", .(low = mean(rpca_cluster %in% c("R00", "R09"))), by = section][order(low)]
rep_sec <- as.character(lowf$section[1]); message("representative section: ", rep_sec)
sec <- vis[section == rep_sec]
d <- as.matrix(dist(cbind(sec$x, sec$y)[seq_len(min(nrow(sec), 400)), ])); diag(d) <- Inf
spacing <- median(apply(d, 1, min))
PANEL_MM <- 70
fb <- ggplot(sec, aes(x, -y)) +
  pts(aes(colour = ctype), size = 0.85 * PANEL_MM * spacing / max(diff(range(sec$x)), diff(range(sec$y))), stroke = 0, shape = 16) +
  scale_colour_manual(values = TYPE_COL, name = NULL, drop = FALSE) + coord_equal() + theme_void_cns() +
  labs(title = paste(rep_sec, "section")) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0)) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 1.6)))

# c: marker dot plot by class
vc <- read_h5(file.path(sr, "input/GSE352523/counts_csc.h5")); vc <- vc[, vis$unit_id]; vx <- lognorm(vc)
gm <- c("ACTA2", "TAGLN", "CNN1", "DES", "ACTG2", "FN1", "BGN", "VCAN", "LTBP2", "DCN", "CFD", "FBLN1", "SFRP2",
        "IGKC", "JCHAIN", "SPP1", "C1QC", "CD74", "FABP4", "PLIN1", "MPZ", "S100B")
miss <- setdiff(gm, rownames(vx)); if (length(miss)) message("markers absent: ", paste(miss, collapse = ", "))
dd <- dot_data(vx, vc, as.character(vis$ctype), gm, levels = levels(vis$ctype))
fwrite(dd, file.path(vd, "fig5_cell_type_marker_dotplot_data.tsv"), sep = "\t")
fc <- dotplot_cns(dd)

# d: composition by section
cp <- vis[, .N, by = .(section, ctype)][, frac := N / sum(N), by = section]
fwrite(dcast(cp, section ~ ctype, value.var = "frac", fill = 0), file.path(vd, "fig5_cell_type_by_section.tsv"), sep = "\t")
fd <- ggplot(cp, aes(frac * 100, section, fill = ctype)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = TYPE_COL, name = NULL) + scale_y_discrete(limits = rev) +
  scale_x_continuous(expand = c(0, 0), name = "Spots (%)") + labs(y = NULL, title = "Composition by section") +
  theme_cns() + theme(legend.position = "none")

fig5 <- (fa | fb) / (fc | fd) + plot_layout(heights = c(1.1, 1))
save_fig(fig5, file.path(figdir, "Fig5_Visium_cell_types"), COL_DOUBLE, 140)

# Single panels of Fig5, one file each
pdir <- file.path(figdir, "Fig5_Visium_cell_types_panels"); dir.create(pdir, showWarnings = FALSE)
# stand-alone Fig5a: smaller canvas, larger text (labels 7 pt, title 8 pt, axis keys 6.5 pt)
fa_panel <- ggplot(vis_sh, aes(UMAP1, UMAP2)) + pts(aes(colour = ctype), size = 0.25, stroke = 0, shape = 16, alpha = 0.85) +
  geom_text_repel(data = lab, aes(label = ctype), size = 7 / .pt, family = FONT, colour = INK,
                  min.segment.length = 0, segment.size = 0.25, bg.color = "white", bg.r = 0.12, box.padding = 0.35, seed = 3) +
  scale_colour_manual(values = TYPE_COL, guide = "none") +
  umap_axes(vis, ratio = r_narrow, offset = 0.07, text_size = 6.5) + coord_fixed(r_narrow) +
  theme_void_cns(base = 7) + theme(plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(0, 0, 2, 0))) +
  labs(title = sprintf("Visium, %s spots", format(nrow(vis), big.mark = ",")))
save_fig(fa_panel, file.path(pdir, "Fig5a_UMAP_cell_types"), 62, 54)
save_fig(fb, file.path(pdir, "Fig5b_representative_section"), 75, 90)
# stand-alone Fig5c: vertical (genes as rows, cell types as columns), larger text, smaller canvas
dv <- copy(dd)[, group := factor(group, levels = rev(levels(group)))]
fc_panel <- ggplot(dv, aes(group, gene)) +
  geom_point(aes(size = pct * 100, fill = z), shape = 21, colour = "white", stroke = 0.15) +
  scale_fill_gradientn(colours = SEQ_NAVY, name = "Scaled\nmean", limits = c(-2.5, 2.5), oob = squish,
                       guide = guide_colourbar(barwidth = unit(1.8, "mm"), barheight = unit(14, "mm"), order = 1)) +
  scale_size_area(max_size = 3.6, name = "% detected", breaks = c(25, 50, 75, 100), limits = c(0, 100),
                  guide = guide_legend(override.aes = list(fill = "#7a7a7a", colour = "#7a7a7a"), order = 2)) +
  scale_y_discrete(limits = rev) + labs(x = NULL, y = NULL) + theme_cns(base = 7) +
  theme(axis.text.y = element_text(face = "italic", size = 7), axis.text.x = element_text(size = 7, angle = 45, hjust = 1, vjust = 1),
        axis.line = element_blank(), panel.border = element_rect(fill = NA, linewidth = 0.25, colour = INK),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
        legend.key.size = unit(3, "mm"), legend.spacing.y = unit(2, "mm"), plot.margin = margin(2, 2, 2, 2))
save_fig(fc_panel, file.path(pdir, "Fig5c_marker_dotplot"), 58, 96)
save_fig(fd + theme(legend.position = "bottom", plot.margin = margin(2, 8, 2, 2)) + guides(fill = guide_legend(nrow = 1)),
         file.path(pdir, "Fig5d_composition_by_section"), 100, 80)
