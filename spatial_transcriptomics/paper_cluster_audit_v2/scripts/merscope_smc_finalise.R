#!/usr/bin/env Rscript
# Final SMC subtype call. Rule (stricter than the first pass in chosen_resolution.tsv):
# the lowest resolution that resolves an SMC3-like AND an SMC4-like subcluster, where the SMC4-like
# subcluster is rare (<= 10% of SMCs), as Mizrak et al. describe SMC3/SMC4 as rare subtypes.
# A subcluster is <sig>-like when every signature gene has log2FC > 1 vs the remaining SMCs and n >= 100.
# Usage: Rscript merscope_smc_finalise.R <smc subcluster dir>
args <- commandArgs(trailingOnly = TRUE); sd <- args[[1]]
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(presto) })
obj <- readRDS(file.path(sd, "merscope_smc_subcluster.rds"))
scan <- fread(file.path(sd, "signature_scan_by_resolution.tsv"))
N <- ncol(obj)
scan[, SMC4_rare := SMC4_like & n <= 0.10 * N]
res_ok <- scan[, .(smc3 = any(SMC3_like), smc4 = any(SMC4_rare)), by = resolution][smc3 & smc4]
pick <- min(res_ok$resolution)
message("final resolution: ", pick)
sp <- scan[resolution == pick]
sp[, class := fifelse(SMC4_rare, "SMC4-like", fifelse(SMC3_like, "SMC3-like", fifelse(SMC2_like, "SMC2-like",
              fifelse(SMC5_like, "SMC5-like", "No distinct paper marker"))))]
sp[, smc_sub := paste0("S", cluster)]
fwrite(sp, file.path(sd, "final_subcluster_classes.tsv"), sep = "\t")
writeLines(c(sprintf("final_resolution\t%s", pick),
             "rule\tlowest resolution with SMC3-like and rare (<=10% of SMCs) SMC4-like subclusters; signature genes log2FC > 1 vs other SMCs, n >= 100"),
           file.path(sd, "final_resolution.tsv"))
obj$smc_sub <- paste0("S", obj[[paste0("SCT_snn_res.", pick)]][, 1])
obj$smc_class <- sp$class[match(obj$smc_sub, sp$smc_sub)]
mk <- wilcoxauc(obj, group_by = "smc_sub", seurat_assay = "SCT", assay = "data")
fwrite(mk, file.path(sd, "final_subcluster_markers_all.tsv"), sep = "\t")
md <- obj@meta.data
md$UMAP1 <- Embeddings(obj, "umap")[, 1]; md$UMAP2 <- Embeddings(obj, "umap")[, 2]
fwrite(md[, c("unit_id", "sample_id", "donor_id", "disease", "x", "y", "total_counts", "detected_genes",
              "cluster_primary", "smc_sub", "smc_class", "UMAP1", "UMAP2")],
       file.path(sd, "final_smc_subtypes.tsv.gz"), sep = "\t")
bydonor <- md[, c("donor_id", "smc_class")]
tab <- as.data.frame(table(donor_id = bydonor$donor_id, smc_class = bydonor$smc_class))
tab <- merge(tab, as.data.frame(table(donor_id = bydonor$donor_id)), by = "donor_id", suffixes = c("", "_smc_total"))
tab$fraction_of_smc <- tab$Freq / tab$Freq_smc_total
fwrite(tab, file.path(sd, "final_smc_class_by_donor.tsv"), sep = "\t")
fwrite(as.data.frame(table(original_cluster = md$cluster_primary, smc_class = md$smc_class)),
       file.path(sd, "final_original_cluster_to_smc_class.tsv"), sep = "\t")
message("done")
