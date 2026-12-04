#!/usr/bin/env Rscript
# Atlas main cell types (the 13 labels of the atlas `celltype` column, as on the atlas UMAP) mapped onto every
# spatial section with RCTD (level CT, 02_run_rctd_v3.R).
#   Visium GSE352523  : each spot coloured by the atlas type with the largest RCTD weight (full mode)
#   MERSCOPE GSE241870: each cell coloured by its RCTD first type (doublet mode); rejected cells in light grey
# Colours are the atlas UMAP colours (celltype_colors in 06_ST_gse274572/ST_human_gse274572.R).
# Output: figures/CT_section_maps/ (one panel per section + an overview per platform) and
#         results/{visium,merscope}_CT_* tables.
# Optional 3rd argument "merged": VSMC and "VSMC and Mesenchymal" are shown as one class "VSMC" (their RCTD
# weights summed per spot; MERSCOPE first types relabelled), written to figures/CT_section_maps_VSMC_merged/.
# Usage: Rscript 06_figures_celltype_maps.R <spatial_aorta root> <asv1 dir> [merged]
args <- commandArgs(trailingOnly = TRUE)
top <- args[[1]]; asv <- args[[2]]
MERGE <- length(args) >= 3 && args[[3]] == "merged"
sfx <- if (MERGE) "_VSMC_merged" else ""
sr <- file.path(top, "standardized_reanalysis")
source(file.path(sr, "paper_cluster_audit_v2/scripts/fig_theme.R"))
suppressPackageStartupMessages(library(patchwork))
pts <- if (requireNamespace("ggrastr", quietly = TRUE)) function(...) ggrastr::geom_point_rast(..., raster.dpi = 600) else geom_point
rd <- function(f) fread(cmd = if (grepl("gz$", f)) paste("gzip -dc", shQuote(f)) else paste("cat", shQuote(f)))
res <- file.path(asv, "results"); dir.create(res, showWarnings = FALSE)
odir <- file.path(asv, "figures", paste0("CT_section_maps", sfx))
dir.create(file.path(odir, "Visium"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(odir, "MERSCOPE"), recursive = TRUE, showWarnings = FALSE)
B <- 7

CT_COL <- c("VSMC and Mesenchymal" = "#E5D2DD", "Macrophage" = "#53A85F", "Monocyte and Neutrophil" = "#F1BB72",
            "T cell" = "#F3B1A0", "Endothelial" = "#D6E7A3", "NK cell" = "#57C3F3", "Fibroblast" = "#476D87",
            "Fibro_like macro" = "#E95C59", "VSMC" = "#E59CC4", "Neuronal cell" = "#AB3282", "Mast cell" = "#23452F",
            "B cell" = "#BD956A", "Pericyte" = "#8C549C")
NA_LAB <- "Not assigned"
if (MERGE) CT_COL <- CT_COL[names(CT_COL) != "VSMC and Mesenchymal"]
COL <- c(CT_COL, setNames("#D9D9D9", NA_LAB))

leg <- function(ncol) guide_legend(ncol = ncol, override.aes = list(size = 2.2))
map_theme <- function() theme_void_cns(B) +
  theme(plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(0, 0, 1.5, 0)),
        legend.position = "bottom", legend.text = element_text(size = 7), legend.key.size = unit(2.8, "mm"),
        legend.spacing.y = unit(0, "mm"), legend.margin = margin(2, 0, 0, 0), plot.margin = margin(2, 2, 2, 2))
# point size (mm) so neighbouring units nearly touch: median nearest-neighbour distance in panel mm
nn_size <- function(d, tw, frac) {
  s <- if (nrow(d) > 1) {
    i <- sample.int(nrow(d), min(500, nrow(d)))
    median(vapply(i, function(k) sort(sqrt((d$x - d$x[k])^2 + (d$y - d$y[k])^2))[2], 0))
  } else 1
  frac * s * tw / diff(range(d$x)) * 0.75   # 0.75: ggplot size unit is about 0.75 of the drawn diameter in mm...
}
set.seed(1)

section_map <- function(d, title, size, rev_y, legend = TRUE, cols = COL) {
  d <- d[order(type == NA_LAB, decreasing = TRUE)]
  rx <- diff(range(d$x)); ry <- diff(range(d$y))
  p <- ggplot(d, aes(x, y)) + pts(aes(colour = type), size = size, stroke = 0, shape = 16, show.legend = TRUE) +
    # scale bar only for MERSCOPE (coordinates in µm); Visium coordinates are image pixels
    { if (rev_y) NULL else { sb <- scale_bar(d, 500); sb[[2]]$aes_params$size <- 6.5 / .pt; sb[[2]]$aes_params$vjust <- 1.5; sb } } +
    scale_colour_manual(values = cols, limits = names(cols), name = NULL, drop = FALSE, guide = if (legend) leg(3) else "none") +
    labs(title = title) + map_theme()
  p <- if (rev_y) p + scale_y_reverse() + coord_equal(clip = "off")
       else p + expand_limits(y = min(d$y) - 0.09 * ry) + coord_equal(expand = FALSE, clip = "off")
  p
}
dims <- function(d, wmax) { rx <- diff(range(d$x)); ry <- diff(range(d$y)) * 1.09
  tw <- if (rx >= ry) wmax else wmax * rx / ry; c(tw = tw, th = tw * ry / rx) }

## Visium ------------------------------------------------------------------------------------
vis <- rd(file.path(sr, "paper_cluster_audit_v2/visium_rpca_integrated/rpca_assignments.tsv.gz"))[, .(unit_id, sample_id, x, y)]
meta_v <- rd(file.path(sr, "paper_cluster_audit_v2/metadata/GSE352523_sample_metadata_v2.tsv"))
w <- rd(file.path(asv, "rctd/visium_CT/weights_full.tsv.gz"))
if (MERGE) { w[, VSMC := VSMC + `VSMC and Mesenchymal`]; w[, `VSMC and Mesenchymal` := NULL] }
types <- intersect(names(CT_COL), names(w))
wm <- as.matrix(w[, ..types])
vt <- data.table(unit_id = w$unit_id, type = types[max.col(wm, ties.method = "first")], max_w = apply(wm, 1, max))
v <- merge(vis, vt, by = "unit_id")
v <- merge(v, meta_v[, .(sample_id, library_name, group_paper)], by = "sample_id")
v[, type := factor(type, levels = names(COL))]
v[, section := sprintf("%s · %s", group_paper, library_name)]
fwrite(v[, .(unit_id, sample_id, library_name, group_paper, x, y, dominant_type = type, max_weight = max_w)],
       file.path(res, paste0("visium_CT_dominant_type_per_spot", sfx, ".tsv.gz")), sep = "\t")
fwrite(dcast(v[, .N, by = .(section, type)][, pct := round(100 * N / sum(N), 1), by = section], section ~ type,
             value.var = "pct", fill = 0), file.path(res, paste0("visium_CT_dominant_type_pct_by_section", sfx, ".tsv")), sep = "\t")
fwrite(w[, lapply(.SD, mean), .SDcols = types][, scope := "all spots"], file.path(res, paste0("visium_CT_mean_weight", sfx, ".tsv")), sep = "\t")

# order and rows as in the H&E overview: HC + first two sTAA | other three sTAA | four MFS
sec_order <- c("HC \u00b7 C017TOT", "HC \u00b7 C018TOT", "sTAA \u00b7 T012CB", "sTAA \u00b7 T018CA",
               "sTAA \u00b7 T009CB", "sTAA \u00b7 T011CB", "sTAA \u00b7 T004",
               "MFS \u00b7 TAA_M011A", "MFS \u00b7 TAA_M012B", "MFS \u00b7 TAA_MO12A", "MFS \u00b7 MO17B")
stopifnot(setequal(sec_order, unique(v$section)))
vp <- list()
for (s in sec_order) {
  d <- v[section == s]; dm <- dims(d, 62)
  sz <- nn_size(d, dm[["tw"]], 1.25)
  p <- section_map(d, sprintf("Visium %s (%s spots)", s, format(nrow(d), big.mark = ",")), sz, rev_y = TRUE, cols = CT_COL)
  f <- gsub("[^A-Za-z0-9]+", "_", s)
  save_fig(p, file.path(odir, "Visium", paste0("Visium_", f)), max(dm[["tw"]], 95) + 3, dm[["th"]] + 30)
  # overview: every section in a square frame (as the H&E capture-area squares), drawn to fill it
  half <- max(diff(range(d$x)), diff(range(d$y))) / 2 * 1.04
  cx <- mean(range(d$x)); cy <- mean(range(d$y))
  vp[[s]] <- section_map(d, s, nn_size(d, 40 * diff(range(d$x)) / (2 * half), 1.25), rev_y = TRUE, cols = CT_COL) +
    expand_limits(x = c(cx - half, cx + half), y = c(cy - half, cy + half)) + coord_equal(expand = FALSE, clip = "off") +
    theme(plot.title = element_text(size = 7.5, hjust = 0.5))   # centred, as on the H&E overview
}
vp <- c(vp[1:7], list(plot_spacer()), vp[8:11])   # row 2 has three sections
pv <- wrap_plots(vp, ncol = 4) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom") & guides(colour = leg(4))
save_fig(pv, file.path(odir, "Visium_all_sections"), 180, 168)
# the same overview split in two figures: HC + sTAA (rows 1-2) and MFS (row 3), each with the full legend
vcol <- function(ps) wrap_plots(ps, ncol = 4) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom") & guides(colour = leg(4))
save_fig(vcol(vp[1:8]), file.path(odir, "Visium_sections_HC_sTAA"), 180, 122)
save_fig(vcol(vp[9:12]), file.path(odir, "Visium_sections_MFS"), 180, 76)

## MERSCOPE -----------------------------------------------------------------------------------
mer <- rd(file.path(sr, "GSE241870/units_annotated.tsv.gz"))[!is.na(x) & !is.na(y), .(unit_id, donor_id, x, y)]
rm_ <- rd(file.path(asv, "rctd/merscope_CT/results_doublet.tsv.gz"))
m <- merge(mer, rm_[, .(unit_id, spot_class, first_type, second_type)], by = "unit_id", all.x = TRUE)
if (MERGE) for (k in c("first_type", "second_type")) m[get(k) == "VSMC and Mesenchymal", (k) := "VSMC"]
m[, type := fifelse(is.na(spot_class) | spot_class == "reject", NA_LAB, first_type)]
m[, type := factor(type, levels = names(COL))]
m[, section := trimws(sub("Male", "male ", sub("Female", "female", gsub("_", " ", donor_id))))]
fwrite(m[, .(unit_id, donor_id, x, y, spot_class, first_type, second_type, plotted_type = type)],
       file.path(res, paste0("merscope_CT_cell_assignments", sfx, ".tsv.gz")), sep = "\t")
fwrite(dcast(m[, .N, by = .(section, type)][, pct := round(100 * N / sum(N), 1), by = section], section ~ type,
             value.var = "pct", fill = 0), file.path(res, paste0("merscope_CT_type_pct_by_section", sfx, ".tsv")), sep = "\t")
fwrite(m[, .N, by = .(spot_class)], file.path(res, paste0("merscope_CT_spot_class", sfx, ".tsv")), sep = "\t")

for (s in c("Control male", "Control female", "TAA male 1", "TAA male 2", "TAA female")) {
  d <- m[section == s]; if (!nrow(d)) next
  dm <- dims(d, 62)
  p <- section_map(d, sprintf("MERSCOPE %s (%s cells)", s, format(nrow(d), big.mark = ",")), 0.3, rev_y = FALSE)
  save_fig(p, file.path(odir, "MERSCOPE", paste0("MERSCOPE_", gsub(" ", "_", s))), max(dm[["tw"]], 95) + 3, dm[["th"]] + 30)
}
# Overview in the layout of the FigS1 lineage row, all sections at ONE common scale (equal 500 um bars):
# panel widths are proportional to each section's x extent and all panels share the same y extent, so
# coord_equal gives the same mm per um everywhere. Sections are bottom-aligned (bars on one baseline);
# titles share one top line; the shared legend goes underneath, right-aligned.
SEX <- c(Control_Male = "Control \u2642", Control_Female = "Control \u2640", TAA_Male2 = "TAA \u2642 2",
         TAA_Female = "TAA \u2640", TAA_Male1 = "TAA \u2642 1")
secs <- lapply(names(SEX), function(dn) { d <- m[donor_id == dn]; d[, `:=`(x = x - min(x), y = y - min(y))]; d })
names(secs) <- names(SEX)
ymax <- max(vapply(secs, function(d) max(d$y), 0))
TITLE_UM <- 0.10 * ymax; BAR_UM <- 0.10 * ymax; PADX <- 250   # space for title above / bar below / sides (um)
ttl <- SEX   # section name only (cell numbers removed on request)
W <- 180; TITLE_MM <- 1.18 * nchar(ttl) + 2      # 7 pt bold Arial, about 1.18 mm per character, + gap
# each panel at least as wide as its title, then solve for the common scale k (mm per um)
k <- W / sum(vapply(secs, function(d) max(d$x), 0) + 2 * PADX)
for (it in 1:20) {
  wid <- pmax(vapply(secs, function(d) max(d$x), 0) + 2 * PADX, TITLE_MM / k); k <- W / sum(wid)
}
names(wid) <- names(SEX)
mp <- list()
for (dn in names(SEX)) {
  d <- secs[[dn]][order(type == NA_LAB, decreasing = TRUE)]
  xr <- max(d$x); yr <- max(d$y); extra <- wid[[dn]] - (xr + 2 * PADX)   # extra width goes to the right
  x1 <- xr; x0 <- x1 - 500; yb <- -0.35 * BAR_UM
  mp[[dn]] <- ggplot(d, aes(x, y)) + pts(aes(colour = type), size = 0.16, stroke = 0, shape = 16, show.legend = TRUE) +
    annotate("segment", x = x0, xend = x1, y = yb, yend = yb, linewidth = 0.5, colour = INK) +
    annotate("text", x = (x0 + x1) / 2, y = yb, label = "500 \u00b5m", vjust = 1.4, size = 5.5 / .pt, family = FONT) +
    annotate("text", x = 0, y = ymax + 0.3 * TITLE_UM, hjust = 0, vjust = 0, size = 7 / .pt, fontface = "bold", family = FONT,
             label = ttl[[dn]]) +
    scale_colour_manual(values = COL, limits = names(COL), name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(-PADX, xr + PADX + extra)) + scale_y_continuous(limits = c(-BAR_UM, ymax + TITLE_UM)) +
    coord_equal(expand = FALSE, clip = "off") + theme_void_cns(B) + theme(plot.margin = margin(0, 0, 0, 0))
}
pm <- wrap_plots(mp, nrow = 1, widths = wid) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "right", legend.text = element_text(size = 7),
        legend.key.size = unit(2.6, "mm"), legend.spacing.x = unit(0.5, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(1, 0, 0, 0)) &
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2.2)))
H <- (ymax + TITLE_UM + BAR_UM) * k + 9            # panels + two legend rows
save_fig(pm, file.path(odir, "MERSCOPE_all_sections"), W, H)
message(sprintf("MERSCOPE overview: common scale, 500 um = %.2f mm; canvas %.0f x %.1f mm", 500 * k, W, H))
message("done")
