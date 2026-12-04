#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
input <- args[[1]]
out <- args[[2]]
cohort <- args[[3]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(igraph)
  library(Matrix)
  library(rhdf5)
  library(data.table)
})
seed <- 131L
set.seed(seed)
targeted <- cohort == "GSE241870"
h5 <- file.path(input, "counts_csc.h5")
genes <- as.vector(h5read(h5, "genes"))
ids <- as.vector(h5read(h5, "unit_ids"))
sample_meta <- fread(cmd = paste("gzip -dc", shQuote(file.path(input, "units.tsv.gz"))), data.table = FALSE)
stopifnot(identical(ids, sample_meta$unit_id), !anyDuplicated(genes), !anyDuplicated(ids))
rownames(sample_meta) <- sample_meta$unit_id
counts <- sparseMatrix(i = h5read(h5, "indices"), p = h5read(h5, "indptr"),
                       x = as.numeric(h5read(h5, "data")), dims = c(length(genes), length(ids)),
                       dimnames = list(genes, ids), index1 = FALSE)
stopifnot(all(colSums(counts) <= sample_meta$total_counts),
          all(colSums(counts) > 0))
message(cohort, ": ", nrow(counts), " features x ", ncol(counts), " units")
if (any(colSums(counts) != sample_meta$total_counts)) {
  message("Shared panel counts differ from complete-library sizes. Using original counts as denominator.")
}
object <- CreateSeuratObject(counts, meta.data = sample_meta)
# Preserve the original symbols in output when Seurat adjusts feature names.
symbols <- setNames(genes, rownames(object))
filtered_genes <- rowSums(counts > 0) >= if (targeted) 20L else 30L
technical <- grepl("^(MT-|RPS[0-9]|RPL[0-9]|HB[AB][0-9]?$|Blank|Negative)", genes, ignore.case = TRUE)
eligible <- rownames(object)[filtered_genes & !technical]
normalize <- as(object[["RNA"]]$counts %*% Diagonal(x = 10000/sample_meta$total_counts), "dgCMatrix")
dimnames(normalize) <- dimnames(object[["RNA"]]$counts)
log_matrix <- normalize
log_matrix@x <- log1p(log_matrix@x)
object[["RNA"]]$data <- log_matrix

if (targeted) {
  features <- eligible
  dims <- 1:20
} else {
  object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
  features <- head(intersect(VariableFeatures(object), eligible), 2000)
  dims <- 1:30
}
VariableFeatures(object) <- features
stopifnot(length(features) > max(dims))
message(cohort, ": PCA and kNN graph with ", length(features), " features")
object <- ScaleData(object, features = features, verbose = FALSE)
object <- RunPCA(object, features = features, npcs = max(dims), seed.use = seed, verbose = FALSE)
object <- FindNeighbors(object, dims = dims, k.param = 20, prune.SNN = 1/15, verbose = FALSE)
snn <- object@graphs$RNA_snn
graph <- graph_from_adjacency_matrix(snn, mode = "undirected", weighted = TRUE, diag = FALSE)

cluster <- function(resolution) {
  set.seed(seed)
  v <- membership(cluster_leiden(graph, objective_function = "modularity",
                                 resolution = resolution, n_iterations = 4L))
  frequency <- sort(table(v), decreasing = TRUE)
  levels <- setNames(sprintf("C%02d", seq_along(frequency) - 1L), names(frequency))
  unname(levels[as.character(v)])
}
low <- cluster(.35)
primary <- cluster(.60)
high <- cluster(.95)
stopifnot(length(primary) == length(ids))
object$cluster_primary <- primary
object$cluster_low <- low
object$cluster_high <- high
Idents(object) <- primary
object <- RunUMAP(object, reduction = "pca", dims = dims, n.neighbors = 25, min.dist = .35,
                  seed.use = seed, verbose = FALSE)
embedding <- Embeddings(object, "umap")
fwrite(cbind(sample_meta, UMAP1 = embedding[, 1], UMAP2 = embedding[, 2],
             cluster_primary = primary, cluster_low = low, cluster_high = high),
       file.path(out, "units_clustered.tsv.gz"), sep = "\t")
fwrite(data.frame(feature = unname(symbols[features])), file.path(out, "embedding_features.tsv"), sep = "\t")

choose2 <- function(n) n * (n - 1) / 2
adjusted_rand <- function(a,b) {
  overlap <- table(a,b)
  pairs <- choose2(sum(overlap))
  left <- sum(choose2(rowSums(overlap)))
  right <- sum(choose2(colSums(overlap)))
  expected <- left*right/pairs
  maximum <- (left+right)/2
  if (maximum == expected) return(ifelse(identical(a,b), 1, NA))
  (sum(choose2(overlap))-expected)/(maximum-expected)
}
fwrite(data.frame(comparison = c("primary_0.60_vs_low_0.35", "primary_0.60_vs_high_0.95"),
                  adjusted_rand = c(adjusted_rand(primary, low), adjusted_rand(primary, high)),
                  primary_clusters = length(unique(primary)),
                  comparator_clusters = c(length(unique(low)),length(unique(high)))),
       file.path(out, "resolution_sensitivity.tsv"), sep = "\t")

panel <- c("ACTA2","TAGLN","MYH11","CARMN","CNN1","MYLK","MYL9","TPM2","RGS5","PDGFRB","KCNJ8",
           "ABCC9","NOTCH3","COL1A1","COL1A2","DCN","LUM","COL3A1","PDGFRA","PI16","CCDC80","PODN",
           "SERPINF1","FN1","AEBP1","IGFBP6","MFAP2","PECAM1","VWF","CLDN5","CDH5","EMCN","KDR",
           "ADGRL4","LDB2","EGFL7","ACKR1","LYVE1","PROX1","PDPN","PLVAP","C1QA","C1QB","C1QC",
           "CD163","CD68","MS4A7","FCER1G","LST1","TYROBP","AIF1","MRC1","S100A8","S100A9",
           "IL1B","FCGR3A","ITGAX","CXCL8","PTPRC","CD3D","CD3E","CD2","TRAC","TRBC2","CCR7",
           "NKG7","GNLY","PRF1","KLRD1","CCL5","MS4A1","CD79A","CD79B","BANK1","CD74",
           "MZB1","JCHAIN","IGKC","KIT","TPSAB1","TPSB2","HPGDS","CPA3","RGS13","GATA2",
           "PLP1","S100B","SOX10","NRXN1","CADM2","PPARG","ADIPOQ","FABP4","PLIN1",
           "HBA1","HBA2","HBB","PPBP","PF4","POSTN","COL8A1","CARTPT","ADAMTS4","NR4A3",
           "SPP1","LGALS3","VCAN","MKI67","CDKN2A")
cluster_names <- sort(unique(primary))
assignment <- sparseMatrix(i = seq_along(primary), j = match(primary, cluster_names), x = 1,
                           dims = c(length(primary), length(cluster_names)))
expr_sum <- as.matrix(normalize %*% assignment)
detected_sum <- as.matrix((counts > 0) %*% assignment)
expr_log <- as.matrix(log_matrix %*% assignment)
cluster_n <- as.numeric(colSums(assignment))
marker_list <- vector("list", length(cluster_names))
panel_list <- marker_list
for (i in seq_along(cluster_names)) {
  n <- cluster_n[[i]]
  rest <- ncol(counts)-n
  avg <- expr_sum[,i] / n
  avg_rest <- (rowSums(expr_sum)-expr_sum[,i]) / rest
  pct <- detected_sum[,i]/n
  pct_rest <- (rowSums(detected_sum)-detected_sum[,i])/rest
  logfc <- log2((avg+.1)/(avg_rest+.1))
  stats <- data.frame(cluster = cluster_names[[i]], gene = genes, n_units = n, mean_per10k = avg,
                      mean_log1p = expr_log[,i]/n, pct_detected = pct, pct_rest = pct_rest,
                      log2fc_vs_rest = logfc)
  rank <- order(-(logfc*sqrt(pct)), genes)
  marker_list[[i]] <- head(stats[rank[pct[rank] >= .10 & logfc[rank] >= .25], ], 35L)
  present <- intersect(panel, genes)
  panel_list[[i]] <- stats[match(present, genes), ]
}
fwrite(rbindlist(marker_list), file.path(out, "cluster_top_markers.tsv"), sep = "\t")
fwrite(rbindlist(panel_list), file.path(out, "lineage_marker_statistics.tsv"), sep = "\t")
fwrite(data.frame(gene = panel, measured_in_panel = panel %in% genes),
       file.path(out, "lineage_marker_coverage.tsv"), sep = "\t")
fwrite(as.data.frame(table(cluster = primary, sample_id = sample_meta$sample_id)),
       file.path(out, "cluster_by_section.tsv"), sep = "\t")

object[["RNA"]]$scale.data <- NULL
saveRDS(object, file.path(out, "seurat_cohort.rds"), compress = TRUE)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
message(cohort, ": ", length(cluster_names), " primary clusters complete")
