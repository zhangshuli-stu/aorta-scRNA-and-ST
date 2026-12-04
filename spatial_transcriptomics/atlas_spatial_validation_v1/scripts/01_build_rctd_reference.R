#!/usr/bin/env Rscript
# Build donor-balanced RCTD references from the scRNA atlas at two label levels.
#   L1 lineage : Mural, Fibroblast, Endothelial, Macrophage, Mono/Neutrophil, T, NK, B, Mast, Neuronal
#   L2 subtype : VSMC0-5, MSC, Pericyte, FB0-8, EC0-6 + immune/neuronal lineages as in L1
# FB cells without a subtype ("Fibroblast", 3,509 cells) are left out of L2 so they cannot act as a
# catch-all class. Each label keeps at most MAX_CELLS cells, sampled with probability inversely
# proportional to the donor's cell count in that label, so every donor contributes about equally.
# Usage: Rscript 01_build_rctd_reference.R <aorta root> <out dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
root <- args[[1]]; out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table) })
MAX_CELLS <- 3000L; MIN_CELLS <- 25L
set.seed(20261203)

atlas <- readRDS(file.path(root, "02_Celltype/sce.celltype.final.rds"))
meta <- as.data.table(atlas[[]], keep.rownames = "cell")
counts <- LayerData(atlas, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(counts), meta$cell))
rm(atlas); invisible(gc())

r <- as.character(meta$celltype_refined)
l1 <- r
l1[grepl("^VSMC[0-9]$|^MSC$|^Pericyte$", r)] <- "Mural"
l1[grepl("^FB[0-9]$|^Fibroblast$", r)] <- "Fibroblast"
l1[grepl("^EC[0-9]$", r)] <- "Endothelial"
l1[r %in% c("Macrophage", "Fibro_like macro")] <- "Macrophage"
l1[r == "Monocyte and Neutrophil"] <- "Mono/Neutrophil"
l2 <- fifelse(l1 %in% c("Mural", "Fibroblast", "Endothelial"), r, l1)
l2[r == "Fibroblast"] <- NA_character_
meta[, `:=`(L1 = l1, L2 = l2)]
fwrite(meta[, .N, by = .(L1, L2, celltype_refined)][order(L1, L2)], file.path(out, "label_levels.tsv"), sep = "\t")

pick <- function(lab) {
  d <- meta[!is.na(get(lab)), .(cell, lab = get(lab), donor_uid)]
  d[, w := 1 / .N, by = .(lab, donor_uid)]
  d[, keep := {
    if (.N <= MAX_CELLS) rep(TRUE, .N) else seq_len(.N) %in% sample.int(.N, MAX_CELLS, prob = w)
  }, by = lab]
  d <- d[keep == TRUE]
  d[lab %in% d[, .N, by = lab][N >= MIN_CELLS]$lab]
}
for (lab in c("L1", "L2")) {
  d <- pick(lab)
  m <- counts[, d$cell]
  m <- m[Matrix::rowSums(m) > 0, ]
  ref <- list(counts = m, cell_types = setNames(factor(d$lab), d$cell),
              nUMI = setNames(Matrix::colSums(m), d$cell), donor = setNames(d$donor_uid, d$cell))
  saveRDS(ref, file.path(out, paste0("rctd_reference_", lab, ".rds")))
  fwrite(d[, .(cells = .N, donors = uniqueN(donor_uid)), by = .(label = lab)][order(label)],
         file.path(out, paste0("rctd_reference_", lab, "_composition.tsv")), sep = "\t")
  message(lab, ": ", ncol(m), " cells, ", nrow(m), " genes, ", nlevels(ref$cell_types), " labels")
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_reference.txt"))
message("done")
