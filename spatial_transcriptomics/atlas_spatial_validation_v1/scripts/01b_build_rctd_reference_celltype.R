#!/usr/bin/env Rscript
# Build a donor-balanced RCTD reference at the atlas's own main cell-type level ("CT"): the 13 labels of the
# `celltype` column shown on the atlas UMAP (VSMC, VSMC and Mesenchymal, Pericyte, Fibroblast, Endothelial,
# Macrophage, Fibro_like macro, Monocyte and Neutrophil, T cell, NK cell, B cell, Mast cell, Neuronal cell).
# Same sampling as 01_build_rctd_reference.R: at most MAX_CELLS per label, weighted so donors contribute equally.
# Usage: Rscript 01b_build_rctd_reference_celltype.R <aorta root> <out dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
root <- args[[1]]; out <- args[[2]]
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table) })
MAX_CELLS <- 3000L
set.seed(20261203)
atlas <- readRDS(file.path(root, "02_Celltype/sce.celltype.final.rds"))
meta <- as.data.table(atlas[[]], keep.rownames = "cell")
counts <- LayerData(atlas, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(counts), meta$cell))
rm(atlas); invisible(gc())
d <- meta[!is.na(celltype), .(cell, lab = as.character(celltype), donor_uid)]
d[, w := 1 / .N, by = .(lab, donor_uid)]
d[, keep := if (.N <= MAX_CELLS) rep(TRUE, .N) else seq_len(.N) %in% sample.int(.N, MAX_CELLS, prob = w), by = lab]
d <- d[keep == TRUE]
m <- counts[, d$cell]
m <- m[Matrix::rowSums(m) > 0, ]
ref <- list(counts = m, cell_types = setNames(factor(d$lab), d$cell),
            nUMI = setNames(Matrix::colSums(m), d$cell), donor = setNames(d$donor_uid, d$cell))
saveRDS(ref, file.path(out, "rctd_reference_CT.rds"))
fwrite(d[, .(cells = .N, donors = uniqueN(donor_uid)), by = .(label = lab)][order(label)],
       file.path(out, "rctd_reference_CT_composition.tsv"), sep = "\t")
message("CT: ", ncol(m), " cells, ", nrow(m), " genes, ", nlevels(ref$cell_types), " labels")
message("done")
