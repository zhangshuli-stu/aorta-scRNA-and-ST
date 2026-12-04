#!/usr/bin/env Rscript
# Map the atlas reference onto a spatial dataset with RCTD (spacexr).
#   visium   : GSE352523, the 21,514 spots of the RPCA analysis, doublet_mode = "full" (proportions per spot)
#   merscope : GSE241870, segmented cells with coordinates, doublet_mode = "doublet" (type per cell);
#              thresholds lowered for the 140-gene panel (all panel genes kept, low UMI floors)
# Usage: Rscript 02_run_rctd.R <spatial_aorta root> <asv1 dir> <visium|merscope> <L1|L2> [cores]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 4, args[[3]] %in% c("visium", "merscope"), args[[4]] %in% c("L1", "L2"))
top <- args[[1]]; asv <- args[[2]]; ds <- args[[3]]; lev <- args[[4]]
cores <- if (length(args) >= 5) as.integer(args[[5]]) else 32L
.libPaths(c(file.path(asv, "r-lib"), .libPaths()))
suppressPackageStartupMessages({ library(spacexr); library(Matrix); library(data.table); library(rhdf5) })
sr <- file.path(top, "standardized_reanalysis")
out <- file.path(asv, "rctd", paste0(ds, "_", lev)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) fread(cmd = if (grepl("gz$", f)) paste("gzip -dc", shQuote(f)) else paste("cat", shQuote(f)))
read_h5 <- function(h5) {
  g <- as.vector(h5read(h5, "genes")); i <- as.vector(h5read(h5, "unit_ids"))
  sparseMatrix(i = h5read(h5, "indices"), p = h5read(h5, "indptr"), x = as.numeric(h5read(h5, "data")),
               dims = c(length(g), length(i)), dimnames = list(g, i), index1 = FALSE)
}
# RCTD labels must be plain names; keep a map back to the display labels
safe <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

ref <- readRDS(file.path(asv, "reference", paste0("rctd_reference_", lev, ".rds")))
# Some atlas datasets (GSE222318) carry non-integer, corrected counts; RCTD needs integers, so round them
# and record how many cells were affected
nonint <- Matrix::colSums(ref$counts != round(ref$counts)) > 0
fwrite(data.table(donor = ref$donor, nonint)[, .(cells = .N, cells_noninteger = sum(nonint)), by = donor][cells_noninteger > 0],
       file.path(out, "reference_noninteger_counts_by_donor.tsv"), sep = "\t")
message("reference cells with non-integer counts (rounded): ", sum(nonint), " of ", length(nonint))
ref$counts@x <- round(ref$counts@x); ref$counts <- drop0(ref$counts)
ref$nUMI <- setNames(Matrix::colSums(ref$counts), colnames(ref$counts))
lab_map <- data.table(display = levels(ref$cell_types), rctd = safe(levels(ref$cell_types)))
fwrite(lab_map, file.path(out, "label_map.tsv"), sep = "\t")
ct <- factor(safe(as.character(ref$cell_types)))
names(ct) <- names(ref$cell_types)
reference <- Reference(ref$counts, ct, ref$nUMI, n_max_cells = 3000)
rm(ref); invisible(gc())

if (ds == "visium") {
  units <- rd(file.path(sr, "paper_cluster_audit_v2/visium_rpca_integrated/rpca_assignments.tsv.gz"))
  cnt <- read_h5(file.path(sr, "input/GSE352523/counts_csc.h5"))
  pars <- list(UMI_min = 100, counts_MIN = 10, CELL_MIN_INSTANCE = 25)
  mode <- "full"
} else {
  units <- rd(file.path(sr, "GSE241870/units_annotated.tsv.gz"))[!is.na(x) & !is.na(y)]
  cnt <- read_h5(file.path(sr, "input/GSE241870/counts_csc.h5"))
  pars <- list(UMI_min = 10, counts_MIN = 5, UMI_min_sigma = 30, CELL_MIN_INSTANCE = 25,
               gene_cutoff = 0, fc_cutoff = 0, gene_cutoff_reg = 0, fc_cutoff_reg = 0)
  mode <- "doublet"
}
cnt <- cnt[, units$unit_id]
coords <- data.frame(x = units$x, y = units$y, row.names = units$unit_id)
puck <- SpatialRNA(coords, cnt, setNames(Matrix::colSums(cnt), units$unit_id))
message(ds, " ", lev, ": ", ncol(cnt), " units, ", nrow(cnt), " genes, shared with reference: ",
        length(intersect(rownames(cnt), rownames(reference@counts))))

obj <- do.call(create.RCTD, c(list(puck, reference, max_cores = cores), pars))
obj <- run.RCTD(obj, doublet_mode = mode)
saveRDS(obj, file.path(out, "rctd_object.rds"))
fwrite(data.table(gene = obj@internal_vars$gene_list_reg), file.path(out, "genes_used_reg.tsv"))

disp <- setNames(lab_map$display, lab_map$rctd)
if (mode == "full") {
  w <- as.matrix(normalize_weights(obj@results$weights))
  colnames(w) <- disp[colnames(w)]
  fwrite(data.table(unit_id = rownames(w), w), file.path(out, "weights_full.tsv.gz"), sep = "\t")
} else {
  res <- as.data.table(obj@results$results_df, keep.rownames = "unit_id")
  for (k in c("first_type", "second_type")) set(res, j = k, value = disp[as.character(res[[k]])])
  w <- as.matrix(normalize_weights(obj@results$weights))
  colnames(w) <- disp[colnames(w)]
  fwrite(res, file.path(out, "results_doublet.tsv.gz"), sep = "\t")
  fwrite(data.table(unit_id = rownames(w), w), file.path(out, "weights_full.tsv.gz"), sep = "\t")
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("done")
