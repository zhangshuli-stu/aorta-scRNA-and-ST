#!/usr/bin/env Rscript
# Lineage-level (L1) validation figures: the scRNA atlas mapped onto the spatial data with RCTD.
#   a  MERSCOPE: RCTD atlas type per cell vs the de novo MERSCOPE lineages (row %)
#   b  Visium: mean RCTD weight of each atlas type in each RPCA cluster
#   c  Visium: adventitia vs media enrichment of each atlas type, one point per donor
#   d  MERSCOPE section coloured by RCTD atlas type (largest section, TAA male 1)
#   e  Visium section (MFS TAA_M012B, as Fig5b): Mural and Fibroblast weights per spot
# Single panels go to figures/L1_panels/, the overview to figures/Fig_atlas_L1_validation.
# Usage: Rscript 05_figures_L1.R <spatial_aorta root> <asv1 dir>
args <- commandArgs(trailingOnly = TRUE)
top <- args[[1]]; asv <- args[[2]]
sr <- file.path(top, "standardized_reanalysis")
source(file.path(sr, "paper_cluster_audit_v2/scripts/fig_theme.R"))
pts <- if (requireNamespace("ggrastr", quietly = TRUE)) function(...) ggrastr::geom_point_rast(..., raster.dpi = 600) else geom_point
rd <- function(f) fread(cmd = if (grepl("gz$", f)) paste("gzip -dc", shQuote(f)) else paste("cat", shQuote(f)))
res <- file.path(asv, "results")
fdir <- file.path(asv, "figures"); pdir <- file.path(fdir, "L1_panels"); dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
B <- 7   # base text size (pt)

ATLAS <- c("Mural", "Fibroblast", "Endothelial", "Macrophage", "Mono/Neutrophil", "T cell", "NK cell", "B cell",
           "Mast cell", "Neuronal cell")
NA_LAB <- "Not assigned"
# colours follow the de novo classes: Mural = SMC blue, Fibroblast yellow, Endothelial green, myeloid red;
# lymphoid and mast cells dark grey; neuronal aqua (validated PAL5 slot); not assigned light grey
ATLAS_COL <- c("Mural" = PAL5[["blue"]], "Fibroblast" = PAL5[["yellow"]], "Endothelial" = PAL5[["green"]],
               "Macrophage / monocyte" = PAL5[["red"]], "Lymphoid / mast" = INK2, "Neuronal" = PAL5[["aqua"]],
               "Not assigned" = GREY_BG)
collapse <- function(x) fcase(x %in% c("Macrophage", "Mono/Neutrophil"), "Macrophage / monocyte",
                              x %in% c("T cell", "NK cell", "B cell", "Mast cell"), "Lymphoid / mast",
                              x == "Neuronal cell", "Neuronal", x %in% ATLAS, x, default = "Not assigned")
LIN <- c("SMC", "Transitional mural-fibroblast", "Fibroblast", "Endothelial", "Myeloid")

## a. MERSCOPE confusion ---------------------------------------------------------------
cm <- rd(file.path(res, "merscope_L1_vs_denovo_lineage.tsv"))
cm[grepl("^Not assigned", atlas_type), atlas_type := NA_LAB]
cm <- cm[, .(N = sum(N)), by = .(lineage, atlas_type)][, pct := 100 * N / sum(N), by = lineage]
cm <- CJ(lineage = LIN, atlas_type = c(ATLAS, NA_LAB))[cm, on = .(lineage, atlas_type), `:=`(N = i.N, pct = i.pct)]
cm[is.na(pct), `:=`(N = 0L, pct = 0)]
nlin <- cm[, .(n = sum(N)), by = lineage]
big <- function(n) formatC(n, big.mark = ",", format = "d")
cm[, row_lab := factor(sprintf("%s (%s)", lineage, big(nlin$n[match(lineage, nlin$lineage)])),
                       levels = rev(sprintf("%s (%s)", LIN, big(nlin$n[match(LIN, nlin$lineage)]))))]
cm[, atlas_type := factor(atlas_type, levels = c(ATLAS, NA_LAB))]
pa <- ggplot(cm, aes(atlas_type, row_lab, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(pct >= 1, sprintf("%.0f", pct), ""), colour = pct > 50), size = 6 / .pt, family = FONT) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK), guide = "none") +
  scale_fill_gradientn(colours = SEQ_NAVY, limits = c(0, 100), name = "% of\nlineage",
                       guide = guide_colourbar(barwidth = unit(1.8, "mm"), barheight = unit(16, "mm"))) +
  scale_x_discrete(position = "top") + labs(x = "Atlas type (RCTD)", y = NULL, title = "MERSCOPE de novo lineage (cells)") +
  theme_cns(B) + theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0), axis.line = element_blank(),
                       axis.ticks = element_blank(), panel.grid = element_blank(),
                       plot.title = element_text(size = 8, face = "bold"), plot.title.position = "plot")

## b. Visium mean weights by cluster ---------------------------------------------------
mw <- rd(file.path(res, "visium_L1_mean_weight_by_cluster.tsv"))
vis <- rd(file.path(sr, "paper_cluster_audit_v2/visium_rpca_integrated/rpca_assignments.tsv.gz"))
CL_ORDER <- c("R02", "R03", "R08", "R01", "R07", "R04", "R05", "R06", "R10", "R00", "R09")
CL_TYPE <- c(R02 = "SMC", R03 = "SMC", R08 = "SMC", R01 = "Fibroblast", R07 = "Fibroblast", R04 = "Immune (plasma)",
             R05 = "Immune (myeloid)", R06 = "Adipose", R10 = "Nerve", R00 = "Low depth", R09 = "Low depth")
nspot <- vis[, .N, by = rpca_cluster]
mwl <- melt(mw, id.vars = "rpca_cluster", variable.name = "atlas_type", value.name = "w")
mwl[, atlas_type := factor(atlas_type, levels = ATLAS)]
lab_b <- sprintf("%s %s (%s)", CL_ORDER, CL_TYPE[CL_ORDER], big(nspot$N[match(CL_ORDER, nspot$rpca_cluster)]))
mwl[, row_lab := factor(lab_b[match(rpca_cluster, CL_ORDER)], levels = rev(lab_b))]
pb <- ggplot(mwl, aes(atlas_type, row_lab, fill = w)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(w >= 0.1, sprintf("%.2f", w), ""), colour = w > 0.45), size = 5.5 / .pt, family = FONT) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK), guide = "none") +
  scale_fill_gradientn(colours = SEQ_NAVY, limits = c(0, 0.9), oob = squish, name = "Mean\nweight",
                       guide = guide_colourbar(barwidth = unit(1.8, "mm"), barheight = unit(16, "mm"))) +
  scale_x_discrete(position = "top") + labs(x = "Atlas type (RCTD)", y = NULL, title = "Visium cluster (spots)") +
  theme_cns(B) + theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0), axis.line = element_blank(),
                       axis.ticks = element_blank(), panel.grid = element_blank(),
                       plot.title = element_text(size = 8, face = "bold"), plot.title.position = "plot")

## c. Visium adventitia vs media, per donor ---------------------------------------------
lay <- rd(file.path(res, "visium_L1_layer_by_donor.tsv"))
lsum <- lay[, .(med = median(log2_adv_vs_media, na.rm = TRUE), up = sum(log2_adv_vs_media > 0, na.rm = TRUE),
                n = sum(!is.na(log2_adv_vs_media))), by = label][order(med)]
lay[, label := factor(label, levels = lsum$label)]; lsum[, label := factor(label, levels = lsum$label)]
pc <- ggplot(lay, aes(log2_adv_vs_media, label)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = INK2, linetype = 2) +
  geom_point(size = 0.9, colour = INK2, alpha = 0.7, position = position_jitter(height = 0.15, width = 0, seed = 1)) +
  geom_point(data = lsum, aes(x = med), shape = "|", size = 4, colour = INK) +
  geom_text(data = lsum, aes(x = max(lay$log2_adv_vs_media, na.rm = TRUE) + 0.6, label = sprintf("%d/%d", up, n)),
            size = 6 / .pt, family = FONT, colour = INK, hjust = 0) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(x = expression(log[2]~"(adventitia / media weight)"), y = NULL,
       title = "Visium layers, one point per donor") +
  theme_cns(B) + theme(plot.title = element_text(size = 8, face = "bold"))

## d. MERSCOPE section coloured by RCTD type ----------------------------------------------
asg <- rd(file.path(res, "merscope_L1_cell_assignments.tsv.gz"))
mer <- rd(file.path(sr, "GSE241870/units_annotated.tsv.gz"))[!is.na(x) & !is.na(y), .(unit_id, donor_id, x, y)]
asg <- merge(asg, mer[, .(unit_id, x, y)], by = "unit_id")
asg[, atlas_col := factor(collapse(first_type), levels = names(ATLAS_COL))]
big_donor <- asg[, .N, by = donor_id][order(-N)]$donor_id[1]
d <- asg[donor_id == big_donor]
rx <- diff(range(d$x)); ry <- diff(range(d$y)) * 1.09
tw <- 70; th <- tw * ry / rx
pd <- ggplot(d[order(atlas_col == "Not assigned", decreasing = TRUE)], aes(x, y)) +
  pts(aes(colour = atlas_col), size = 0.3, stroke = 0, shape = 16) +
  { sb <- scale_bar(d, 500); sb[[2]]$aes_params$size <- 6.5 / .pt; sb[[2]]$aes_params$vjust <- 1.5; sb } +
  expand_limits(y = min(d$y) - 0.09 * diff(range(d$y))) +
  scale_colour_manual(values = ATLAS_COL, name = NULL, drop = FALSE,
                      guide = guide_legend(ncol = 2, override.aes = list(size = 2))) +
  coord_equal(expand = FALSE, clip = "off") + theme_void_cns(B) +
  labs(title = sprintf("MERSCOPE %s, atlas type per cell", sub("Male", "male ", sub("Female", "female", gsub("_", " ", big_donor))))) +
  theme(plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(0, 0, 1.5, 0)),
        legend.position = "bottom", legend.text = element_text(size = 6.5), legend.key.size = unit(2.6, "mm"),
        legend.margin = margin(2, 0, 0, 0), plot.margin = margin(2, 2, 2, 2))

## e. Visium section: Mural and Fibroblast weights -----------------------------------------
w <- rd(file.path(asv, "rctd/visium_L1/weights_full.tsv.gz"))
meta_v <- rd(file.path(sr, "paper_cluster_audit_v2/metadata/GSE352523_sample_metadata_v2.tsv"))
sec <- meta_v[grepl("M012B", library_name)]$sample_id[1]
v <- merge(vis[sample_id == sec, .(unit_id, x, y)], w[, .(unit_id, Mural, Fibroblast)], by = "unit_id")
vl <- melt(v, id.vars = c("unit_id", "x", "y"), variable.name = "atlas_type", value.name = "w")
pe <- ggplot(vl[order(w)], aes(x, y, colour = w)) + pts(size = 0.55, stroke = 0, shape = 16) +
  facet_wrap(~atlas_type, nrow = 1) + scale_y_reverse() + coord_equal() +
  scale_colour_gradientn(colours = SEQ_NAVY, limits = c(0, 1), name = "RCTD\nweight",
                         guide = guide_colourbar(barwidth = unit(1.8, "mm"), barheight = unit(14, "mm"))) +
  labs(title = sprintf("Visium %s (%s spots)", meta_v[sample_id == sec]$library_name, format(nrow(v), big.mark = ","))) +
  theme_void_cns(B) + theme(plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(0, 0, 1.5, 0)),
                            strip.text = element_text(size = 7), legend.text = element_text(size = 6.5))

## save ------------------------------------------------------------------------------------
save_fig(pa, file.path(pdir, "L1a_MERSCOPE_atlas_vs_denovo"), 105, 52)
save_fig(pb, file.path(pdir, "L1b_Visium_weight_by_cluster"), 112, 70)
save_fig(pc, file.path(pdir, "L1c_Visium_adventitia_vs_media"), 80, 62)
save_fig(pd, file.path(pdir, "L1d_MERSCOPE_section_atlas_types"), tw + 3, th + 19)
save_fig(pe, file.path(pdir, "L1e_Visium_section_mural_fibroblast"), 100, 58)
fwrite(cm[order(lineage, atlas_type)], file.path(pdir, "L1a_data.tsv"), sep = "\t")
fwrite(lsum, file.path(pdir, "L1c_data.tsv"), sep = "\t")
message("done")
