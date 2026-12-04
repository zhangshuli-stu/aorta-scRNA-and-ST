#!/usr/bin/env Rscript
# Fig1 / FigS1 revision r5: as r4, with Fibroblast (green) and Endothelial (yellow) colours swapped.
# The transitional Fig1 is written to Fig1_MERSCOPE (file renamed by the user).
#   transitional: C06 -> "Transitional mural-fibroblast" (own class)
#   fibroblast:   C06 -> "Fibroblast"
# C11 (one cell) not shown in either variant.
# Usage: Rscript fig1_lineages_r5.R <spatial_aorta root> <v2 dir> <transitional|fibroblast>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3, args[[3]] %in% c("transitional", "fibroblast"))
variant <- args[[3]]
top <- args[[1]]; v2 <- args[[2]]
sr <- file.path(top, "standardized_reanalysis")
source(file.path(v2, "scripts/fig_theme.R"))
suppressPackageStartupMessages({ library(Matrix); library(rhdf5); library(ggrastr) })
figdir <- file.path(v2, "figures"); dir.create(figdir, showWarnings = FALSE)
rd <- function(f) fread(cmd = if (grepl("gz$", f)) paste("gzip -dc", shQuote(f)) else paste("cat", shQuote(f)), data.table = TRUE)
read_h5 <- function(h5) {
  g <- as.vector(h5read(h5, "genes")); i <- as.vector(h5read(h5, "unit_ids"))
  sparseMatrix(i = h5read(h5, "indices"), p = h5read(h5, "indptr"), x = as.numeric(h5read(h5, "data")),
               dims = c(length(g), length(i)), dimnames = list(g, i), index1 = FALSE)
}
lognorm <- function(m) { dn <- dimnames(m); m <- m %*% Diagonal(x = 1e4 / pmax(colSums(m), 1)); m@x <- log1p(m@x); dimnames(m) <- dn; m }
pts <- function(...) rasterise(geom_point(...), dpi = 600, dev = "ragg")
# Small multiples with equal aspect per section (facet_wrap cannot combine free scales and coord_equal)
sections <- function(df, by, layer_fn, ncol, legend = "bottom") {
  lv <- if (is.factor(df[[by]])) levels(droplevels(df[[by]])) else sort(unique(df[[by]]))
  ps <- lapply(lv, function(k) layer_fn(df[get(by) == k]) + coord_equal() + theme_void_cns() +
                 labs(title = NULL, subtitle = k) + theme(plot.subtitle = element_text(size = 6, hjust = 0.5)))
  wrap_plots(ps, ncol = ncol, guides = "collect") & theme(legend.position = legend)
}
TAG <- theme(plot.tag = element_text(size = 8, face = "bold", family = FONT))
donor_order_mer <- c("Control_Male", "Control_Female", "TAA_Male1", "TAA_Male2", "TAA_Female")
donor_lab_mer <- c(Control_Male = "Control ♂", Control_Female = "Control ♀", TAA_Male1 = "TAA ♂ 1",
                   TAA_Male2 = "TAA ♂ 2", TAA_Female = "TAA ♀")

# =====================================================================  MERSCOPE
mer <- rd(file.path(sr, "GSE241870/units_annotated.tsv.gz"))
lin_map <- c("VSMC / mural" = "SMC", "Fibroblast / ECM" = "Fibroblast", "Myeloid" = "Myeloid",
             "Endothelial" = "Endothelial", "Mixed / unresolved" = "Mixed mural–stromal")
mer <- mer[cluster_primary != "C11"]
mer[, lineage := lin_map[major_group]]
TRANS <- "Transitional mural-fibroblast"
if (variant == "transitional") {
  mer[cluster_primary == "C06", lineage := TRANS]
  lv <- c("SMC", TRANS, "Fibroblast", "Myeloid", "Endothelial")
} else {
  mer[cluster_primary == "C06", lineage := "Fibroblast"]
  lv <- c("SMC", "Fibroblast", "Myeloid", "Endothelial")
}
mer[, lineage := factor(lineage, levels = lv)]
LIN_COL <- c(SMC = PAL5[["blue"]], Fibroblast = PAL5[["yellow"]], Myeloid = PAL5[["red"]], Endothelial = PAL5[["green"]])
LIN_COL[TRANS] <- PAL_TRANS; LIN_COL <- LIN_COL[lv]
mer[, donor := factor(donor_lab_mer[donor_id], levels = donor_lab_mer[donor_order_mer])]
mc <- read_h5(file.path(sr, "input/GSE241870/counts_csc.h5"))
mc <- mc[, mer$unit_id]; mx <- lognorm(mc)

# Fig 1a UMAP lineage
set.seed(1); mer_sh <- mer[sample(.N)]
lab1 <- mer[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = lineage]
f1a <- ggplot(mer_sh, aes(UMAP1, UMAP2)) + pts(aes(colour = lineage), size = 0.35, stroke = 0, shape = 16, alpha = 0.8) +
  geom_text_repel(data = lab1, aes(label = lineage), size = 6 / .pt, family = FONT, colour = INK,
                  min.segment.length = 0, segment.size = 0.2, bg.color = "white", bg.r = 0.12, box.padding = 0.4, seed = 1) +
  scale_colour_manual(values = LIN_COL, guide = "none") + umap_axes(mer) + coord_equal() +
  theme_void_cns() + labs(title = sprintf("MERSCOPE, %s cells", format(nrow(mer), big.mark = ",")))
# Fig 1b representative section (TAA male 1)
sec <- mer[donor_id == "TAA_Male1" & !is.na(x)]
f1b <- ggplot(sec, aes(x, y)) + pts(aes(colour = lineage), size = 0.22, stroke = 0, shape = 16) +
  scale_colour_manual(values = LIN_COL, name = NULL, guide = guide_legend(override.aes = list(size = 1.6))) +
  scale_bar(sec, 500) + coord_equal() + theme_void_cns() + labs(title = "TAA ♂ 1 section") +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0)) + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 1.6)))
# Fig 1c dot plot of the published lineage markers
g1 <- c("MYH11", "CNN1", "CARMN", "NOTCH3", "PDGFRB", "NR4A3", "ADAMTS4", "CCDC80", "PODN", "SERPINF1", "PI16", "PECAM1", "VWF", "MS4A7", "FCER1G")
dd1 <- dot_data(mx, mc, as.character(mer$lineage), g1, levels = levels(mer$lineage))
f1c <- dotplot_cns(dd1)
# Fig 1d composition by donor
cp <- mer[, .N, by = .(donor, lineage)][, frac := N / sum(N), by = donor]
f1d <- ggplot(cp, aes(frac * 100, donor, fill = lineage)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = LIN_COL, name = NULL) + scale_y_discrete(limits = rev) +
  scale_x_continuous(expand = c(0, 0), name = "Cells (%)") + labs(y = NULL, title = "Composition by donor") +
  theme_cns() + theme(legend.position = "none")
fig1 <- (f1a | f1b) / (f1c | f1d) + plot_layout(heights = c(1.2, 1))
save_fig(fig1, file.path(figdir, if (variant == "transitional") "Fig1_MERSCOPE" else paste0("Fig1_MERSCOPE_lineages_r5_", variant)), COL_DOUBLE, 135)

# Single panels of Fig1_MERSCOPE, one file each (transitional variant only)
if (variant == "transitional") {
  pdir <- file.path(figdir, "Fig1_MERSCOPE_panels"); dir.create(pdir, showWarnings = FALSE)
  # stand-alone Fig1a: smaller canvas, larger text (labels 7 pt, title 8 pt, axis keys 6.5 pt)
  f1a_panel <- ggplot(mer_sh, aes(UMAP1, UMAP2)) + pts(aes(colour = lineage), size = 0.2, stroke = 0, shape = 16, alpha = 0.8) +
    geom_text_repel(data = lab1, aes(label = lineage), size = 7 / .pt, family = FONT, colour = INK,
                    min.segment.length = 0, segment.size = 0.25, bg.color = "white", bg.r = 0.12, box.padding = 0.35, seed = 1) +
    scale_colour_manual(values = LIN_COL, guide = "none") + umap_axes(mer, text_size = 6.5) + coord_equal() +
    theme_void_cns(base = 7) + theme(plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(0, 0, 2, 0))) +
    labs(title = sprintf("MERSCOPE, %s cells", format(nrow(mer), big.mark = ",")))
  save_fig(f1a_panel, file.path(pdir, "Fig1a_UMAP_lineages"), 60, 52)
  save_fig(f1b, file.path(pdir, "Fig1b_TAA_male1_section"), 100, 72)
  save_fig(f1c, file.path(pdir, "Fig1c_marker_dotplot"), 105, 68)
  save_fig(f1d + theme(legend.position = "bottom", plot.margin = margin(2, 8, 2, 2)) + guides(fill = guide_legend(nrow = 2)),
           file.path(pdir, "Fig1d_composition_by_donor"), 89, 68)
}

# Supplementary: all five MERSCOPE sections
s1 <- sections(mer[!is.na(x)], "donor", function(d) ggplot(d, aes(x, y)) +
  pts(aes(colour = lineage), size = 0.15, stroke = 0, shape = 16) + scale_bar(d, 500) +
  scale_colour_manual(values = LIN_COL, name = NULL, drop = FALSE, guide = guide_legend(override.aes = list(size = 1.6))), ncol = 3)
save_fig(s1, file.path(figdir, paste0("FigS1_MERSCOPE_all_sections_r5_", variant)), COL_DOUBLE, 140)

message("r5 ", variant, " figures done")

# Single panels of FigS1: one file per MERSCOPE section (transitional variant only)
if (variant == "transitional") {
  sdir <- file.path(figdir, "FigS1_MERSCOPE_sections_panels"); dir.create(sdir, showWarnings = FALSE)
  dn <- levels(droplevels(mer[!is.na(x)]$donor))
  for (i in seq_along(dn)) {
    d <- mer[donor == dn[i] & !is.na(x)]
    # canvas sized to the section's aspect so the title sits right above the tissue; text 6.5-8 pt
    rx <- diff(range(d$x)); ry <- diff(range(d$y)) * 1.09   # 1.09: room for the scale bar and its label below the tissue
    tw <- if (rx >= ry) 62 else 62 * rx / ry; th <- tw * ry / rx
    sb <- scale_bar(d, 500); sb[[2]]$aes_params$size <- 6.5 / .pt; sb[[2]]$aes_params$vjust <- 1.5   # label under the bar, clear of the tissue
    p <- ggplot(d, aes(x, y)) + pts(aes(colour = lineage), size = 0.3, stroke = 0, shape = 16) + sb +
      scale_colour_manual(values = LIN_COL, name = NULL, drop = FALSE,
                          guide = guide_legend(ncol = 2, override.aes = list(size = 2))) +
      expand_limits(y = min(d$y) - 0.09 * diff(range(d$y))) +
      coord_equal(expand = FALSE, clip = "off") + theme_void_cns(base = 7) +
      labs(title = sprintf("%s, %s cells", dn[i], format(nrow(d), big.mark = ","))) +
      theme(plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(0, 0, 1.5, 0)),
            legend.position = "bottom", legend.text = element_text(size = 6.5), legend.key.size = unit(2.6, "mm"), legend.spacing.y = unit(0, "mm"),
            legend.margin = margin(2, 0, 0, 0), plot.margin = margin(2, 2, 2, 2))
    f <- sprintf("FigS1_%02d_%s", i, gsub("[^A-Za-z0-9]+", "_", sub("♂", "male", sub("♀", "female", dn[i]))))
    save_fig(p, file.path(sdir, f), max(tw, 62) + 3, th + 19)
    fwrite(d[, .(unit_id, donor_id, x, y, cluster_primary, lineage)], file.path(sdir, paste0(f, "_cell_types.tsv")), sep = "\t")
  }
}
