#!/usr/bin/env Rscript
# Visium (GSE352523) integrated clustering following Rega et al. 2026 (JEM):
# >=200 features, SCTransform (v2), 30 PCs, sample integration (RPCA), Louvain resolution 0.30.
# Re-runs the paper_cluster_audit RPCA branch with the same seed, adds UMAP, markers,
# per-donor marker replication and reference-weight summaries.
# Usage: Rscript visium_rpca_integrated.R <spatial_aorta root> <out dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
top <- args[[1]]; out <- args[[2]]
root <- file.path(top, "standardized_reanalysis")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(rhdf5); library(data.table); library(presto)
})
seed <- 131L; set.seed(seed)
future::plan(future::sequential)
options(future.globals.maxSize = 32 * 1024^3)

h5 <- file.path(root, "input/GSE352523/counts_csc.h5")
genes <- as.vector(h5read(h5, "genes")); ids <- as.vector(h5read(h5, "unit_ids"))
counts <- sparseMatrix(i = h5read(h5, "indices"), p = h5read(h5, "indptr"),
                       x = as.numeric(h5read(h5, "data")),
                       dims = c(length(genes), length(ids)), dimnames = list(genes, ids), index1 = FALSE)
meta <- fread(cmd = paste("gzip -dc", shQuote(file.path(root, "GSE352523/units_annotated.tsv.gz"))), data.table = FALSE)
meta <- meta[match(ids, meta$unit_id), ]
stopifnot(identical(meta$unit_id, ids))
rownames(meta) <- ids
names(meta)[names(meta) == "UMAP1"] <- "UMAP1_v1"; names(meta)[names(meta) == "UMAP2"] <- "UMAP2_v1"

obj <- CreateSeuratObject(counts, meta.data = meta)
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$sample_id)
obj <- SCTransform(obj, assay = "RNA", vst.flavor = "v2", variable.features.n = 3000L,
                   seed.use = seed, verbose = FALSE)
dims <- 1:30
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, seed.use = seed, verbose = FALSE)
obj <- IntegrateLayers(obj, method = RPCAIntegration, normalization.method = "SCT", orig.reduction = "pca",
                       new.reduction = "integrated.rpca", dims = dims, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "integrated.rpca", dims = dims, k.param = 20, verbose = FALSE)
obj <- FindClusters(obj, algorithm = 1, resolution = 0.30, random.seed = seed, verbose = FALSE)
obj$rpca_cluster <- paste0("R", formatC(as.integer(as.character(Idents(obj))), width = 2, flag = "0"))
obj <- RunUMAP(obj, reduction = "integrated.rpca", dims = dims, seed.use = seed, metric = "cosine", verbose = FALSE)

# Reproducibility vs the earlier audit run
prev <- fread(cmd = paste("gzip -dc", shQuote(file.path(root, "paper_cluster_audit/GSE352523/RPCA/paper_style_assignments.tsv.gz"))), data.table = FALSE)
prev <- prev[match(colnames(obj), prev$unit_id), ]
tab <- table(prev$louvain_0.30, obj$rpca_cluster); n <- sum(tab); s <- function(v) sum(choose(v, 2))
e <- s(rowSums(tab)) * s(colSums(tab)) / choose(n, 2)
ari <- (s(tab) - e) / ((s(rowSums(tab)) + s(colSums(tab))) / 2 - e)
writeLines(sprintf("ARI vs paper_cluster_audit RPCA_0.30: %.4f", ari), file.path(out, "reproducibility.txt"))
message("ARI vs previous RPCA: ", round(ari, 4))

# Markers on log-normalised RNA (joined layers)
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
obj <- NormalizeData(obj, assay = "RNA", verbose = FALSE)
mk <- wilcoxauc(obj, group_by = "rpca_cluster", seurat_assay = "RNA", assay = "data")
mk <- mk[mk$padj < 0.05 & mk$logFC > 0, ]
fwrite(mk[order(mk$group, -mk$logFC), ], file.path(out, "rpca_cluster_markers.tsv"), sep = "\t")

# Per-donor replication of the top 30 markers per cluster
X <- GetAssayData(obj, assay = "RNA", layer = "data")
cl <- obj$rpca_cluster; dn <- obj$donor_id
top30 <- do.call(rbind, lapply(split(mk, mk$group), function(d) head(d[order(-d$logFC), ], 30)))
rep <- do.call(rbind, lapply(seq_len(nrow(top30)), function(i) {
  g <- top30$feature[i]; k <- top30$group[i]
  r <- sapply(sort(unique(dn)), function(d) {
    a <- cl == k & dn == d; b <- cl != k & dn == d
    if (sum(a) < 20 || sum(b) < 20) return(NA)
    log2((mean(expm1(X[g, a])) + 0.1) / (mean(expm1(X[g, b])) + 0.1))
  })
  data.frame(cluster = k, gene = g, logFC_all = top30$logFC[i], auc = top30$auc[i],
             donors_eligible = sum(!is.na(r)), donors_positive = sum(r > 0, na.rm = TRUE))
}))
fwrite(rep, file.path(out, "rpca_marker_donor_replication.tsv"), sep = "\t")

# Reference (scRNA atlas) weights per cluster, from results/GSE352523/<GSM>/celltype_weights.tsv.gz
w <- rbindlist(lapply(unique(obj$sample_id), function(sm) {
  f <- file.path(top, "results/GSE352523", sm, "celltype_weights.tsv.gz")
  if (!file.exists(f)) return(NULL)
  d <- fread(cmd = paste("gzip -dc", shQuote(f))); d$unit_id <- paste0(sm, "__", d$barcode); d
}), fill = TRUE)
w <- as.data.frame(w)
w <- w[w$unit_id %in% colnames(obj), ]
ct <- setdiff(names(w), c("barcode", "unit_id"))
w$rpca_cluster <- obj$rpca_cluster[match(w$unit_id, colnames(obj))]
wm <- aggregate(w[, ct], by = list(rpca_cluster = w$rpca_cluster), FUN = function(v) mean(v, na.rm = TRUE))
fwrite(wm, file.path(out, "rpca_cluster_reference_weights.tsv"), sep = "\t")
message("reference weights for ", nrow(w), " spots")

md <- obj@meta.data
md$UMAP1 <- Embeddings(obj, "umap")[, 1]; md$UMAP2 <- Embeddings(obj, "umap")[, 2]
fwrite(md[, c("unit_id", "barcode", "sample_id", "donor_id", "disease", "subgroup", "x", "y",
              "total_counts", "detected_genes", "cluster_primary", "major_group", "program",
              "rpca_cluster", "UMAP1", "UMAP2")],
       file.path(out, "rpca_assignments.tsv.gz"), sep = "\t")
comp <- as.data.frame.matrix(table(md$rpca_cluster, md$donor_id))
fwrite(cbind(rpca_cluster = rownames(comp), comp), file.path(out, "rpca_cluster_by_donor.tsv"), sep = "\t")
saveRDS(obj, file.path(out, "visium_rpca_integrated.rds"))
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
message("done")
