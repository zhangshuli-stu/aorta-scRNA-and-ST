#!/usr/bin/env Rscript
# Markers of each atlas subtype within its lineage (VSMC/MSC/Pericyte vs other mural; FBx vs other FB;
# ECx vs other EC), from the donor-balanced L2 reference. Flags whether each gene is measured on the
# MERSCOPE panel and in the Visium matrix, so spatial checks use only measurable genes.
# Usage: Rscript 04_subtype_markers.R <spatial_aorta root> <asv1 dir>
args <- commandArgs(trailingOnly = TRUE)
top <- args[[1]]; asv <- args[[2]]
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(presto); library(rhdf5) })
out <- file.path(asv, "results"); dir.create(out, showWarnings = FALSE)
ref <- readRDS(file.path(asv, "reference/rctd_reference_L2.rds"))
lab <- as.character(ref$cell_types)
lin <- fcase(grepl("^VSMC|^MSC$|^Pericyte$", lab), "Mural", grepl("^FB", lab), "Fibroblast",
             grepl("^EC", lab), "Endothelial", default = NA_character_)
x <- ref$counts; x <- x %*% Diagonal(x = 1e4 / Matrix::colSums(x)); x@x <- log1p(x@x)
dimnames(x) <- dimnames(ref$counts)
panel <- function(h5) as.vector(h5read(h5, "genes"))
mer_genes <- panel(file.path(top, "standardized_reanalysis/input/GSE241870/counts_csc.h5"))
vis_genes <- panel(file.path(top, "standardized_reanalysis/input/GSE352523/counts_csc.h5"))

res <- rbindlist(lapply(c("Mural", "Fibroblast", "Endothelial"), function(L) {
  i <- which(lin == L)
  xi <- x[, i]; xi <- xi[Matrix::rowMeans(xi > 0) >= 0.02, ]
  w <- as.data.table(wilcoxauc(xi, lab[i]))
  w[, lineage := L]
  w
}))
setnames(res, c("feature", "group"), c("gene", "subtype"))
res[, `:=`(in_merscope = gene %in% mer_genes, in_visium = gene %in% vis_genes)]
top <- res[logFC > 0.25 & pct_in >= 20 & auc >= 0.6][order(subtype, -auc)][, head(.SD, 30), by = subtype]
fwrite(top[, .(lineage, subtype, gene, auc, logFC, pct_in, pct_out, padj, in_merscope, in_visium)],
       file.path(out, "atlas_subtype_markers_within_lineage.tsv"), sep = "\t")
summ <- top[, .(n_markers = .N, top10 = paste(head(gene, 10), collapse = ", "),
                merscope_markers = paste(head(gene[in_merscope], 6), collapse = ", "),
                n_visium = sum(in_visium)), by = .(lineage, subtype)]
fwrite(summ, file.path(out, "atlas_subtype_marker_summary.tsv"), sep = "\t")
print(summ)
message("done")
