#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
suppressPackageStartupMessages(library(Seurat))
root <- args[[1]]
annotations <- read.delim(args[[2]], check.names = FALSE)
for (dataset in c("GSE352523", "GSE241870")) {
  path <- file.path(root, dataset, "seurat_cohort.rds")
  object <- readRDS(path)
  labels <- annotations[annotations$dataset_id == dataset, ]
  index <- match(object$cluster_primary, labels$cluster)
  stopifnot(length(index) == ncol(object), !anyNA(index), !anyDuplicated(labels$cluster))
  object$major_group <- labels$major_group[index]
  object$program <- labels$program[index]
  object$annotation_confidence <- labels$confidence[index]
  Idents(object) <- object$major_group
  temp <- paste0(path, ".staged")
  saveRDS(object, temp, compress = TRUE)
  stopifnot(file.rename(temp, path))
  message(dataset, ": annotated ", ncol(object), " units; ", length(unique(object$major_group)), " report groups")
}
