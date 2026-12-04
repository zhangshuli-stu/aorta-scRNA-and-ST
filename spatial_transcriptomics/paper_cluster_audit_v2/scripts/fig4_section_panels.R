#!/usr/bin/env Rscript
# One file per Visium section: spot map coloured by the Fig5 cell-type classes (as in Fig4a),
# plus a per-spot annotation table for each section.
# Usage: Rscript fig4_section_panels.R <spatial_aorta root> <v2 dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
top <- args[[1]]; v2 <- args[[2]]
source(file.path(v2, "scripts/fig_theme.R"))
suppressPackageStartupMessages(library(ggrastr))
rd <- function(f) fread(cmd = if (grepl("gz$", f)) paste("gzip -dc", shQuote(f)) else paste("cat", shQuote(f)), data.table = TRUE)
pts <- function(...) rasterise(geom_point(...), dpi = 600, dev = "ragg")

vd <- file.path(v2, "visium_rpca_integrated")
vis <- rd(file.path(vd, "rpca_assignments.tsv.gz"))
# same classes and colours as Fig4 / Fig5 (low-depth R00/R09 assigned to SMC)
type_of <- c(R03 = "SMC", R08 = "SMC", R02 = "SMC", R00 = "SMC", R09 = "SMC",
             R01 = "Fibroblast", R07 = "Fibroblast", R04 = "Immune", R05 = "Immune",
             R06 = "Adipose / nerve", R10 = "Adipose / nerve")
TYPE_COL <- c("SMC" = PAL5[["blue"]], "Fibroblast" = PAL5[["yellow"]], "Immune" = PAL5[["red"]],
              "Adipose / nerve" = GREY_OTHER)
vis[, cell_type := factor(type_of[rpca_cluster], levels = names(TYPE_COL))]
stopifnot(!anyNA(vis$cell_type))
meta_v <- rd(file.path(v2, "metadata/GSE352523_sample_metadata_v2.tsv"))
vis <- merge(vis, meta_v[, .(sample_id, library_name, group_paper)], by = "sample_id")
vis[, group_paper := factor(group_paper, levels = c("HC", "MFS", "sTAA"))]
secs <- unique(vis[order(group_paper, library_name), .(sample_id, group_paper, library_name)])

pdir <- file.path(v2, "figures/Fig4_Visium_sections_panels"); dir.create(pdir, showWarnings = FALSE)
tdir <- file.path(vd, "section_cell_types"); dir.create(tdir, showWarnings = FALSE)
W_MM <- 70                                   # plotting width of the tissue; height follows its aspect
for (i in seq_len(nrow(secs))) {
  s <- secs[i]; d <- vis[sample_id == s$sample_id]
  tag <- sprintf("%02d_%s_%s", i, s$group_paper, s$library_name)
  ttl <- sprintf("%s · %s (%s), %s spots", s$group_paper, s$library_name, s$sample_id, format(nrow(d), big.mark = ","))
  nn <- as.matrix(dist(cbind(d$x, d$y)[seq_len(min(nrow(d), 400)), ])); diag(nn) <- Inf
  spacing <- median(apply(nn, 1, min))
  rx <- diff(range(d$x)); ry <- diff(range(d$y))
  tissue_w <- if (rx >= ry) W_MM else W_MM * rx / ry
  tissue_h <- tissue_w * ry / rx
  p <- ggplot(d, aes(x, -y)) +
    pts(aes(colour = cell_type), size = 0.85 * tissue_w * spacing / rx, stroke = 0, shape = 16) +
    scale_colour_manual(values = TYPE_COL, name = NULL, drop = FALSE,
                        guide = guide_legend(nrow = 1, override.aes = list(size = 1.8))) +
    coord_equal() + theme_void_cns() + labs(title = ttl) +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
  save_fig(p, file.path(pdir, paste0("Fig4a_", tag)), max(tissue_w, 72) + 6, tissue_h + 18)
  fwrite(d[, .(unit_id, barcode, sample_id, library_name, group_paper, x, y, total_counts,
               rpca_cluster, cell_type)][order(barcode)],
         file.path(tdir, paste0(tag, "_cell_types.tsv")), sep = "\t")
}
# per-section counts of each class
fwrite(dcast(vis[, .N, by = .(sample_id, group_paper, library_name, cell_type)],
             sample_id + group_paper + library_name ~ cell_type, value.var = "N", fill = 0)[order(group_paper, library_name)],
       file.path(tdir, "cell_type_counts_by_section.tsv"), sep = "\t")
message("done: ", nrow(secs), " sections")
