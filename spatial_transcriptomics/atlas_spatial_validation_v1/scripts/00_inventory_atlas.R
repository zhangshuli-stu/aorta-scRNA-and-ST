#!/usr/bin/env Rscript
# Inventory of the scRNA atlas labels used for spatial validation.
# Reads the final atlas and the macrophage subtype object; writes cell-level metadata and label tables.
# Usage: Rscript 00_inventory_atlas.R <aorta root> <out dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
root <- args[[1]]; out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(data.table) })

atlas <- readRDS(file.path(root, "02_Celltype/sce.celltype.final.rds"))
meta <- as.data.table(atlas[[]], keep.rownames = "cell")
keep <- intersect(c("cell", "orig.ident", "celltype", "celltype_refined", "celltype1", "donor_uid", "study_id",
                    "group", "group1", "nCount_RNA", "nFeature_RNA"), names(meta))
meta <- meta[, ..keep]
message("atlas cells: ", nrow(meta), "; assays: ", paste(Assays(atlas), collapse = ","),
        "; genes: ", nrow(atlas))
fwrite(meta, file.path(out, "atlas_cell_meta.tsv.gz"), sep = "\t")
fwrite(meta[, .N, by = .(celltype, celltype_refined)][order(celltype, -N)], file.path(out, "atlas_label_table.tsv"), sep = "\t")
fwrite(dcast(meta[, .N, by = .(celltype_refined, group1)], celltype_refined ~ group1, value.var = "N", fill = 0),
       file.path(out, "atlas_refined_by_disease.tsv"), sep = "\t")
fwrite(meta[, .(donors = uniqueN(donor_uid), cells = .N), by = celltype_refined][order(-cells)],
       file.path(out, "atlas_refined_donor_support.tsv"), sep = "\t")
rm(atlas); gc()

# macrophage subtypes are kept in a separate object
for (f in c("03_Subtype/macro/Macrophage_sce.rds", "03_Subtype/macro/Fibro_like_macro_sce.rds")) {
  p <- file.path(root, f); if (!file.exists(p)) next
  o <- readRDS(p); m <- as.data.table(o[[]], keep.rownames = "cell")
  cols <- grep("celltype|subtype|seurat_clusters|donor_uid|group1", names(m), value = TRUE)
  message(f, ": ", nrow(m), " cells; columns: ", paste(cols, collapse = ","))
  fwrite(m[, c("cell", cols), with = FALSE], file.path(out, paste0(sub("\\.rds$", "", basename(f)), "_meta.tsv.gz")), sep = "\t")
  rm(o); gc()
}
message("done")
