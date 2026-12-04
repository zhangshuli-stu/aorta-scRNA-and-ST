#!/usr/bin/env Rscript
# Publication-style figures for paper_cluster_audit_v2.
# Usage: Rscript make_figures.R <spatial_aorta root> <v2 dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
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
mer[, lineage := factor(lin_map[major_group], levels = lin_map)]
LIN_COL <- c(SMC = PAL5[["blue"]], Fibroblast = PAL5[["yellow"]], Myeloid = PAL5[["red"]],
             Endothelial = PAL5[["green"]], "Mixed mural–stromal" = GREY_OTHER)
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
  theme_void_cns() + labs(title = "MERSCOPE, 66,822 cells")
# Fig 1b representative section (TAA male 1)
sec <- mer[donor_id == "TAA_Male1" & !is.na(x)]
f1b <- ggplot(sec, aes(x, y)) + pts(aes(colour = lineage), size = 0.22, stroke = 0, shape = 16) +
  scale_colour_manual(values = LIN_COL, name = NULL, guide = guide_legend(override.aes = list(size = 1.6))) +
  scale_bar(sec, 500) + coord_equal() + theme_void_cns() + labs(title = "TAA ♂ 1 section") +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
# Fig 1c dot plot of the published lineage markers
g1 <- c("MYH11", "CNN1", "CARMN", "CCDC80", "PODN", "SERPINF1", "PECAM1", "VWF", "MS4A7", "FCER1G")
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
save_fig(fig1, file.path(figdir, "Fig1_MERSCOPE_lineages"), COL_DOUBLE, 135)

# Supplementary: all five MERSCOPE sections
s1 <- sections(mer[!is.na(x)], "donor", function(d) ggplot(d, aes(x, y)) +
  pts(aes(colour = lineage), size = 0.15, stroke = 0, shape = 16) + scale_bar(d, 500) +
  scale_colour_manual(values = LIN_COL, name = NULL, drop = FALSE, guide = guide_legend(override.aes = list(size = 1.6))), ncol = 3)
save_fig(s1, file.path(figdir, "FigS1_MERSCOPE_all_sections"), COL_DOUBLE, 140)

# =====================================================================  MERSCOPE SMC subclusters
sd <- file.path(v2, "merscope_smc_subclusters")
smc <- rd(file.path(sd, "final_smc_subtypes.tsv.gz"))
pick <- fread(file.path(sd, "final_resolution.tsv"), header = FALSE)$V2[1]
scan <- rd(file.path(sd, "signature_scan_by_resolution.tsv"))
setnames(smc, "smc_class", "class")
CLS_COL <- c("No distinct paper marker" = "#9dc8f7", "SMC2-like" = PAL5[["aqua"]], "SMC3-like" = PAL_TRANS,
             "SMC4-like" = SMC4_COL, "SMC5-like" = PAL5[["green"]])
smc[, class := factor(class, levels = names(CLS_COL))]
smc[, donor := factor(donor_lab_mer[donor_id], levels = donor_lab_mer[donor_order_mer])]
sub_lv <- smc[, .N, by = .(smc_sub, class)][order(class == "No distinct paper marker", -N)]$smc_sub
lab2 <- smc[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = .(smc_sub, class)]
lab2 <- lab2[class != "No distinct paper marker"]; lab2[, txt := paste0(smc_sub, " ", class)]
set.seed(2); smc_sh <- smc[sample(.N)]; smc_sh <- smc_sh[order(class != "No distinct paper marker")]
f2a <- ggplot(smc_sh, aes(UMAP1, UMAP2)) + pts(aes(colour = class), size = 0.35, stroke = 0, shape = 16, alpha = 0.8) +
  geom_text_repel(data = lab2, aes(label = txt), size = 5.5 / .pt, family = FONT, colour = INK,
                  min.segment.length = 0, segment.size = 0.2, bg.color = "white", bg.r = 0.12, box.padding = 0.35, seed = 2, max.overlaps = 50) +
  scale_colour_manual(values = CLS_COL, name = NULL, drop = TRUE,
                      guide = guide_legend(override.aes = list(size = 1.6, alpha = 1), ncol = 1)) +
  umap_axes(smc) + coord_equal() + theme_void_cns() +
  labs(title = sprintf("SMC re-clustering, %s cells (res. %s)", format(nrow(smc), big.mark = ","), pick)) +
  theme(legend.position = "right")
g2 <- c("MYH11", "CNN1", "CARMN", "ELN", "PLN", "LGR6", "NR4A3", "ADAMTS4", "DACT1", "CARTPT", "TNFRSF11B", "HAS1")
dd2 <- dot_data(mx[, smc$unit_id], mc[, smc$unit_id], smc$smc_sub, g2, levels = sub_lv)
f2b <- dotplot_cns(dd2) + labs(title = "SMC1–5 markers (Mizrak et al.)")
# fraction of SMCs in SMC3-like / SMC4-like classes, per donor
fr <- smc[, .(n = .N), by = .(donor, class)][, frac := n / sum(n), by = donor]
fr <- fr[class %in% c("SMC3-like", "SMC4-like")]
f2c <- ggplot(fr, aes(donor, frac * 100, fill = class)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = CLS_COL, name = NULL) + scale_y_continuous(expand = expansion(c(0, 0.08)), name = "% of SMCs") +
  labs(x = NULL, title = "Rare SMC states by donor") + theme_cns() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
# spatial: SMC3-like / SMC4-like on male TAA vs male control
hl <- merge(mer[donor_id %in% c("Control_Male", "TAA_Male1") & !is.na(x), .(unit_id, x, y, donor)],
            smc[, .(unit_id, class)], by = "unit_id", all.x = TRUE)
hl[, show := fifelse(class %in% c("SMC3-like", "SMC4-like"), as.character(class), "Other cells")]
hl[, show := factor(show, levels = c("Other cells", "SMC3-like", "SMC4-like"))]
hl[, donor := droplevels(donor)]
setorder(hl, show)
f2d <- sections(hl, "donor", function(d) ggplot(d, aes(x, y)) +
  pts(aes(colour = show, size = show), stroke = 0, shape = 16) + scale_bar(d, 500) +
  scale_size_manual(values = c("Other cells" = 0.12, "SMC3-like" = 0.3, "SMC4-like" = 0.3), guide = "none") +
  scale_colour_manual(values = c("Other cells" = GREY_BG, CLS_COL[c("SMC3-like", "SMC4-like")]), name = NULL, drop = FALSE,
                      guide = guide_legend(override.aes = list(size = 1.6))), ncol = 2)
fig2 <- (f2a | f2b) / (f2c | wrap_elements(full = f2d)) + plot_layout(heights = c(1.15, 1), widths = c(1, 1.2))
save_fig(fig2, file.path(figdir, "Fig2_MERSCOPE_SMC_subtypes"), COL_DOUBLE, 160)

# Supplementary: signature scan across resolutions
sc <- copy(scan)
best <- rbindlist(lapply(c("SMC2", "SMC3", "SMC4", "SMC5"), function(s) {
  gs <- list(SMC2 = c("PLN", "LGR6"), SMC3 = c("NR4A3", "ADAMTS4"), SMC4 = c("CARTPT", "TNFRSF11B"), SMC5 = "HAS1")[[s]]
  sc[n >= 100, .(score = max(do.call(pmin, .SD))), by = resolution, .SDcols = gs][, signature := s]
}))
s2 <- ggplot(best, aes(factor(resolution), signature, fill = score)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f", score)), size = 5 / .pt, family = FONT,
            colour = ifelse(best$score > 1.5, "white", INK)) +
  scale_fill_gradientn(colours = SEQ_NAVY, name = "Best subcluster\nmin log2FC", limits = c(0, NA), oob = squish) +
  annotate("rect", xmin = which(levels(factor(best$resolution)) == as.character(pick)) - 0.5, xmax = which(levels(factor(best$resolution)) == as.character(pick)) + 0.5, ymin = 0.5, ymax = 4.5, fill = NA, colour = INK, linewidth = 0.5) +
  labs(x = "Louvain resolution", y = NULL, title = "Paper SMC signatures resolved per resolution (log2FC > 1 = resolved; box = chosen)") +
  theme_cns() + theme(axis.line = element_blank(), axis.ticks = element_blank())
save_fig(s2, file.path(figdir, "FigS2_SMC_signature_resolution_scan"), COL_SINGLE * 1.4, 50)

# Supplementary: original C04 breakdown (why C04 is not SMC4 as a whole)
c4 <- mer[lineage == "SMC", .(in_C04 = cluster_primary == "C04", cartpt = as.vector(mc["CARTPT", unit_id] > 0)), by = .(donor)]
c4s <- c4[, .(rate = mean(cartpt) * 100), by = .(donor, grp = ifelse(in_C04, "Original C04", "Other SMC"))]
s3 <- ggplot(c4s, aes(donor, rate, fill = grp)) +
  geom_col(position = position_dodge(0.75), width = 0.7, colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = c("Original C04" = SMC4_COL, "Other SMC" = "#9dc8f7"), name = NULL) +
  scale_y_continuous(expand = expansion(c(0, 0.08)), name = "CARTPT-detected cells (%)") +
  labs(x = NULL, title = "Original C04 is CARTPT-enriched only in male donors") + theme_cns() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
save_fig(s3, file.path(figdir, "FigS3_original_C04_CARTPT_by_donor"), COL_SINGLE, 65)

# =====================================================================  Visium
vd <- file.path(v2, "visium_rpca_integrated")
vis <- rd(file.path(vd, "rpca_assignments.tsv.gz"))
ann <- rd(file.path(vd, "rpca_cluster_annotation_v2.tsv"))
# Same classes and colours as Fig5_Visium_cell_types (low-depth R00/R09 assigned to SMC)
prog_of <- c(R03 = "SMC", R08 = "SMC", R02 = "SMC", R00 = "SMC", R09 = "SMC",
             R01 = "Fibroblast", R07 = "Fibroblast", R04 = "Immune", R05 = "Immune",
             R06 = "Adipose / nerve", R10 = "Adipose / nerve")
PROG_COL <- c("SMC" = PAL5[["blue"]], "Fibroblast" = PAL5[["yellow"]], "Immune" = PAL5[["red"]],
              "Adipose / nerve" = GREY_OTHER)
vis[, prog := factor(prog_of[rpca_cluster], levels = names(PROG_COL))]
short <- c(R00 = "R00 low-depth", R01 = "R01 adventitial fibroblast", R02 = "R02 synthetic SMC",
           R03 = "R03 contractile SMC", R04 = "R04 plasma cell", R05 = "R05 SPP1+ macrophage",
           R06 = "R06 adipose", R07 = "R07 blood-rich stroma", R08 = "R08 DES+ SMC",
           R09 = "R09 low-depth", R10 = "R10 nerve")
cl_order <- c("R03", "R08", "R02", "R01", "R07", "R04", "R05", "R06", "R10", "R00", "R09")
meta_v <- rd(file.path(v2, "metadata/GSE352523_sample_metadata_v2.tsv"))
vis <- merge(vis, meta_v[, .(sample_id, library_name, group_paper)], by = "sample_id")
vis[, group_paper := factor(group_paper, levels = c("HC", "MFS", "sTAA"))]
vis[, section := factor(paste0(group_paper, " · ", library_name))]
vis[, section := factor(section, levels = unique(vis[order(group_paper, library_name)]$section))]

set.seed(3); vis_sh <- vis[sample(.N)]
lab3 <- vis[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = rpca_cluster]
f3a <- ggplot(vis_sh, aes(UMAP1, UMAP2)) + pts(aes(colour = prog), size = 0.3, stroke = 0, shape = 16) +
  geom_text_repel(data = lab3, aes(label = rpca_cluster), size = 6 / .pt, family = FONT, colour = INK,
                  min.segment.length = 0, segment.size = 0.2, bg.color = "white", bg.r = 0.12, seed = 3) +
  scale_colour_manual(values = PROG_COL, name = NULL, guide = guide_legend(override.aes = list(size = 1.6), ncol = 1)) +
  umap_axes(vis) + coord_equal() + theme_void_cns() + theme(legend.position = "right") +
  labs(title = "Visium, 21,514 spots, RPCA-integrated (11 clusters)")
# donor dominance: original 18 vs integrated 11
dom <- rbind(vis[, .N, by = .(cl = cluster_primary, donor_id)][, .(maxf = max(N) / sum(N)), by = cl][, set := "Original\n(18, unintegrated)"],
             vis[, .N, by = .(cl = rpca_cluster, donor_id)][, .(maxf = max(N) / sum(N)), by = cl][, set := "Corrected\n(11, RPCA)"])
dom[, set := factor(set, levels = unique(set))]
f3b <- ggplot(dom, aes(set, maxf * 100)) +
  geom_hline(yintercept = 80, linetype = "22", linewidth = 0.25, colour = INK2) +
  geom_point(position = position_jitter(width = 0.15, seed = 4), size = 1.1, shape = 21, fill = INK2,
             colour = "white", stroke = 0.2) +
  stat_summary(fun = median, geom = "crossbar", width = 0.45, linewidth = 0.25, colour = INK) +
  annotate("text", x = 2.45, y = 82, label = "80%", size = 5 / .pt, family = FONT, colour = INK2, hjust = 1, vjust = 0) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0), name = "Largest single-donor share (%)") +
  labs(x = NULL, title = "Donor dominance per cluster") + theme_cns()
# marker dot plot
vc <- read_h5(file.path(sr, "input/GSE352523/counts_csc.h5")); vc <- vc[, vis$unit_id]; vx <- lognorm(vc)
g3 <- c("ACTA2", "MYL9", "LMOD1", "DES", "ACTG2", "FN1", "BGN", "VCAN", "LTBP2", "DCN", "CFD", "SFRP2",
        "HBA1", "IGKC", "JCHAIN", "SPP1", "C1QC", "CD74", "FABP4", "PLIN1", "MPZ", "S100B")
dd3 <- dot_data(vx, vc, short[vis$rpca_cluster], g3, levels = short[cl_order])
f3c <- dotplot_cns(dd3) + labs(title = "Cluster markers")
# reference weights heatmap
rw <- rd(file.path(vd, "rpca_cluster_reference_weights.tsv"))
rwl <- melt(rw, id.vars = "rpca_cluster", variable.name = "celltype", value.name = "w")
rwl[, celltype := sub(" \\(VSMC / pericyte\\)", "", celltype)]; rwl[celltype == "Monocyte and Neutrophil", celltype := "Mono/Neut"]
rwl[, rpca_cluster := factor(short[rpca_cluster], levels = rev(short[cl_order]))]
ct_order <- c("Mural", "Fibroblast", "Endothelial", "Macrophage", "Mono/Neut", "B cell", "T cell",
              "NK cell", "Mast cell", "Neuronal cell")
rwl[, celltype := factor(celltype, levels = ct_order)]
f3d <- ggplot(rwl, aes(celltype, rpca_cluster, fill = w)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(w >= 0.1, sprintf("%.2f", w), "")), size = 4.5 / .pt, family = FONT,
            colour = ifelse(rwl$w > 0.5, "white", INK)) +
  scale_fill_gradientn(colours = SEQ_NAVY, limits = c(0, 1), name = "Mean\nweight",
                       guide = guide_colourbar(barwidth = unit(1.5, "mm"), barheight = unit(10, "mm"))) +
  labs(x = NULL, y = NULL, title = "scRNA reference weights") + theme_cns() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank())
fig3 <- (f3a | f3b) / (f3c | f3d) + plot_layout(heights = c(0.85, 1.1), widths = c(1.6, 1))
save_fig(fig3, file.path(figdir, "Fig3_Visium_integrated_clusters"), COL_DOUBLE, 145)

# Fig 4: all sections in tissue space + sequencing depth by section
nn <- vis[, { d <- as.matrix(dist(cbind(x, y)[seq_len(min(.N, 400)), ])); diag(d) <- Inf; .(spacing = median(apply(d, 1, min))) }, by = sample_id]
vis <- merge(vis, nn, by = "sample_id")
PANEL_MM <- 30
f4a <- sections(vis, "section", function(d) ggplot(d, aes(x, -y)) +
  pts(aes(colour = prog), size = 0.85 * PANEL_MM * d$spacing[1] / max(diff(range(d$x)), diff(range(d$y))), stroke = 0, shape = 16) +
  scale_colour_manual(values = PROG_COL, name = NULL, drop = FALSE,
                      guide = guide_legend(override.aes = list(size = 1.8), nrow = 2)), ncol = 4)
dep <- vis[, .(umi = total_counts), by = .(section, group_paper)]
f4b <- ggplot(dep, aes(umi, section, fill = group_paper)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.25, width = 0.6, colour = INK) +
  scale_x_log10(labels = label_comma(), name = "UMI per spot") + scale_y_discrete(limits = rev) +
  scale_fill_manual(values = c(HC = "#e6e6e6", MFS = "#b3b3b3", sTAA = "#6e6e6e"), name = NULL) +
  labs(y = NULL, title = "Depth by section") + theme_cns() + theme(legend.position = "top")
fig4 <- (wrap_elements(full = f4a) | f4b) + plot_layout(widths = c(2.6, 1))
save_fig(fig4, file.path(figdir, "Fig4_Visium_sections_and_depth"), COL_DOUBLE, 140)

# Supplementary: crosswalk original 18 -> corrected 11
cw <- vis[, .N, by = .(cluster_primary, rpca_cluster)][, frac := N / sum(N), by = cluster_primary]
cw[, rpca_cluster := factor(short[rpca_cluster], levels = short[cl_order])]
s4 <- ggplot(cw, aes(rpca_cluster, cluster_primary, fill = frac)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(frac >= 0.15, sprintf("%.0f", frac * 100), "")), size = 4.5 / .pt, family = FONT,
            colour = ifelse(cw$frac > 0.5, "white", INK)) +
  scale_fill_gradientn(colours = SEQ_NAVY, limits = c(0, 1), labels = percent, name = "Share of\noriginal\ncluster") +
  scale_y_discrete(limits = rev) + labs(x = "Corrected cluster", y = "Original cluster",
  title = "Where each original Visium cluster goes after integration") + theme_cns() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank())
save_fig(s4, file.path(figdir, "FigS4_Visium_original_to_corrected"), COL_SINGLE * 1.4, 95)
message("all figures done")
