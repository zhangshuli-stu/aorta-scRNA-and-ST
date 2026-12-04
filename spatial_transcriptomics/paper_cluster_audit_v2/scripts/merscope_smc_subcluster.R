#!/usr/bin/env Rscript
# MERSCOPE (GSE241870) SMC-only subclustering following Mizrak et al. 2023 (ATVB) Figure 2.
# SMC clusters = original clusters with MYH11 enrichment FC > 2 (paper criterion);
# SCTransform + ScaleData, PCA, Louvain on the merged (non-integrated) SMC set.
# Usage: Rscript merscope_smc_subcluster.R <standardized_reanalysis dir> <out dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
root <- args[[1]]; out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(rhdf5); library(data.table); library(presto)
})
seed <- 131L; set.seed(seed)
options(future.globals.maxSize = 32 * 1024^3)

h5 <- file.path(root, "input/GSE241870/counts_csc.h5")
genes <- as.vector(h5read(h5, "genes")); ids <- as.vector(h5read(h5, "unit_ids"))
counts <- sparseMatrix(i = h5read(h5, "indices"), p = h5read(h5, "indptr"),
                       x = as.numeric(h5read(h5, "data")),
                       dims = c(length(genes), length(ids)), dimnames = list(genes, ids), index1 = FALSE)
meta <- fread(cmd = paste("gzip -dc", shQuote(file.path(root, "GSE241870/units_annotated.tsv.gz"))), data.table = FALSE)
meta <- meta[match(ids, meta$unit_id), ]
stopifnot(identical(meta$unit_id, ids))
rownames(meta) <- ids

# ---- Paper criterion: SMC clusters show MYH11 enrichment FC > 2 vs all other cells
lib <- colSums(counts)
norm <- log1p(t(t(counts) / lib) * 1e4)
myh <- norm["MYH11", ]
# Reference = non-mural lineage clusters (fibroblast, endothelial, myeloid). Comparing a
# mural cluster against "all other cells" is uninformative because ~87% of cells are mural.
nonmural <- meta$major_group %in% c("Fibroblast / ECM", "Endothelial", "Myeloid")
crit <- do.call(rbind, lapply(sort(unique(meta$cluster_primary)), function(cl) {
  inn <- meta$cluster_primary == cl
  a <- mean(expm1(myh[inn])); b <- mean(expm1(myh[nonmural & !inn]))
  data.frame(cluster = cl, n = sum(inn), major_group = meta$major_group[inn][1],
             MYH11_mean_in = a, MYH11_mean_nonmural = b, MYH11_FC = a / b,
             MYH11_detect = mean(counts["MYH11", inn] > 0))
}))
# FC > 2 vs non-mural lineages (paper) plus MYH11 detected in >= 75% of cells, so that
# immune/endothelial clusters carrying segmentation spill-over MYH11 are not admitted.
crit$smc_by_paper_criterion <- crit$MYH11_FC > 2 & crit$MYH11_detect >= 0.75 & crit$n >= 50
fwrite(crit, file.path(out, "smc_selection_MYH11_criterion.tsv"), sep = "\t")
print(crit)
smc_clusters <- crit$cluster[crit$smc_by_paper_criterion]
keep <- meta$cluster_primary %in% smc_clusters
message("SMC set: ", sum(keep), " cells from clusters ", paste(smc_clusters, collapse = ","))

obj <- CreateSeuratObject(counts[, keep], meta.data = meta[keep, ])
obj <- SCTransform(obj, assay = "RNA", variable.features.n = nrow(obj), seed.use = seed, verbose = FALSE)
obj <- ScaleData(obj, assay = "SCT", features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 20, seed.use = seed, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:20, k.param = 20, verbose = FALSE)
res_grid <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0)
for (r in res_grid) {
  obj <- FindClusters(obj, algorithm = 1, resolution = r, random.seed = seed, verbose = FALSE)
}
rc <- paste0("SCT_snn_res.", res_grid)
ari <- function(x, y) {
  tab <- table(x, y); n <- sum(tab); s <- function(v) sum(choose(v, 2))
  a <- s(tab); r1 <- s(rowSums(tab)); c1 <- s(colSums(tab)); e <- r1 * c1 / choose(n, 2)
  (a - e) / ((r1 + c1) / 2 - e)
}
# Signature scan: does any subcluster carry the paper's SMC2-5 marker combination (each gene FC > 2
# vs the remaining SMCs, as in the paper's FC > 2 threshold) at each resolution?
cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
nl <- expm1(log1p(t(t(cnt) / colSums(cnt)) * 1e4))
sig <- list(SMC2 = c("PLN", "LGR6"), SMC3 = c("NR4A3", "ADAMTS4"), SMC4 = c("CARTPT", "TNFRSF11B"), SMC5 = c("HAS1"))
sig_genes <- unique(unlist(sig))
scan <- do.call(rbind, lapply(rc, function(col) {
  lab <- obj[[col]][, 1]
  do.call(rbind, lapply(sort(unique(as.character(lab))), function(k) {
    inn <- lab == k
    fc <- log2((Matrix::rowMeans(nl[sig_genes, inn, drop = FALSE]) + 1e-3) / (Matrix::rowMeans(nl[sig_genes, !inn, drop = FALSE]) + 1e-3))
    data.frame(resolution = sub("SCT_snn_res.", "", col), cluster = k, n = sum(inn), t(fc), check.names = FALSE)
  }))
}))
for (s in names(sig)) scan[[paste0(s, "_like")]] <- apply(scan[, sig[[s]], drop = FALSE] > 1, 1, all) & scan$n >= 100
fwrite(scan, file.path(out, "signature_scan_by_resolution.tsv"), sep = "\t")
sweep <- data.frame(resolution = res_grid, n_clusters = sapply(rc, function(c) length(unique(obj[[c]][, 1]))))
sweep$ari_vs_next <- c(sapply(seq_len(length(rc) - 1), function(i) ari(obj[[rc[i]]][, 1], obj[[rc[i + 1]]][, 1])), NA)
for (s in names(sig)) sweep[[paste0("n_", s, "_like")]] <- sapply(res_grid, function(r) sum(scan[[paste0(s, "_like")]][scan$resolution == as.character(r)]))
fwrite(sweep, file.path(out, "resolution_sweep.tsv"), sep = "\t")
print(sweep)
# Primary resolution: the lowest at which both rare subtypes (SMC3-like and SMC4-like) are resolved;
# otherwise the lowest resolution giving five clusters (the paper's count) or nearest to five.
ok <- sweep$n_SMC3_like >= 1 & sweep$n_SMC4_like >= 1
pick <- if (any(ok)) sweep$resolution[which(ok)[1]] else {
  if (any(sweep$n_clusters == 5)) sweep$resolution[which(sweep$n_clusters == 5)[1]] else sweep$resolution[which.min(abs(sweep$n_clusters - 5))]
}
writeLines(c(sprintf("chosen_resolution\t%s", pick), sprintf("rule\t%s", if (any(ok)) "lowest resolution resolving SMC3-like and SMC4-like" else "no resolution resolved both; nearest to five clusters")),
           file.path(out, "chosen_resolution.tsv"))
message("chosen resolution: ", pick)
obj$smc_sub <- paste0("S", obj[[paste0("SCT_snn_res.", pick)]][, 1])
obj <- RunUMAP(obj, dims = 1:20, seed.use = seed, metric = "cosine", verbose = FALSE)

# ---- Markers (wilcoxon on SCT data) and paper signatures
mk <- wilcoxauc(obj, group_by = "smc_sub", seurat_assay = "SCT", assay = "data")
fwrite(mk, file.path(out, "smc_subcluster_markers_all.tsv"), sep = "\t")
sig <- list(SMC2 = c("PLN", "LGR6"), SMC3 = c("NR4A3", "ADAMTS4", "DACT1"),
            SMC4 = c("CARTPT", "TNFRSF11B"), SMC5 = c("HAS1"),
            SMC_core = c("MYH11", "CNN1", "CARMN", "ELN"))
cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
nl <- log1p(t(t(cnt) / colSums(cnt)) * 1e4)
sigtab <- do.call(rbind, lapply(names(sig), function(s) do.call(rbind, lapply(sig[[s]], function(g) {
  do.call(rbind, lapply(sort(unique(obj$smc_sub)), function(cl) {
    inn <- obj$smc_sub == cl
    a <- mean(expm1(nl[g, inn])); b <- mean(expm1(nl[g, !inn]))
    w <- mk[mk$feature == g & mk$group == cl, ]
    data.frame(signature = s, gene = g, subcluster = cl, mean_in = a, mean_rest = b, FC = a / b,
               detect_in = mean(cnt[g, inn] > 0), detect_rest = mean(cnt[g, !inn] > 0),
               auc = w$auc, padj = w$padj)
  }))
}))))
fwrite(sigtab, file.path(out, "paper_signature_by_subcluster.tsv"), sep = "\t")

md <- obj@meta.data
md$UMAP1 <- Embeddings(obj, "umap")[, 1]; md$UMAP2 <- Embeddings(obj, "umap")[, 2]
fwrite(md[, c("unit_id", "sample_id", "donor_id", "disease", "x", "y", "total_counts", "detected_genes",
              "cluster_primary", "smc_sub", rc, "UMAP1", "UMAP2")],
       file.path(out, "smc_subcluster_assignments.tsv.gz"), sep = "\t")
comp <- as.data.frame.matrix(table(md$donor_id, md$smc_sub))
fwrite(cbind(donor_id = rownames(comp), comp), file.path(out, "smc_subcluster_counts_by_donor.tsv"), sep = "\t")
fwrite(as.data.frame(table(original = md$cluster_primary, subcluster = md$smc_sub)),
       file.path(out, "original_cluster_to_smc_subcluster.tsv"), sep = "\t")
saveRDS(obj, file.path(out, "merscope_smc_subcluster.rds"))
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
message("done")
