#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4)
root <- args[[1]]
audit <- args[[2]]
dataset <- args[[3]]
variant <- args[[4]]
targeted <- dataset == "GSE241870"
out <- file.path(audit,dataset,variant)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(rhdf5)
  library(data.table)
})
seed <- 131L
set.seed(seed)
future::plan(future::sequential)
options(future.globals.maxSize = 32 * 1024^3)
base <- file.path(root,dataset)
old <- fread(cmd=paste("gzip -dc",shQuote(file.path(base,"units_annotated.tsv.gz"))),data.table=FALSE)
if (targeted) {
  h5 <- file.path(audit,"merscope_paper_counts.h5")
  meta <- fread(cmd=paste("gzip -dc",shQuote(file.path(audit,"merscope_paper_units.tsv.gz"))),data.table=FALSE)
} else {
  h5 <- file.path(root,"input",dataset,"counts_csc.h5")
  meta <- old[,c("unit_id","barcode","sample_id","donor_id","disease","subgroup","x","y","total_counts","detected_genes")]
}
genes <- as.vector(h5read(h5,"genes"))
ids <- as.vector(h5read(h5,"unit_ids"))
stopifnot(!anyDuplicated(ids), !anyDuplicated(genes), setequal(ids,meta$unit_id))
meta <- meta[match(ids,meta$unit_id),]
rownames(meta) <- ids
counts <- sparseMatrix(i=h5read(h5,"indices"),p=h5read(h5,"indptr"),x=as.numeric(h5read(h5,"data")),
                       dims=c(length(genes),length(ids)),dimnames=list(genes,ids),index1=FALSE)
obj <- CreateSeuratObject(counts,meta.data=meta)
if (variant=="RPCA") {
  obj[["RNA"]] <- split(obj[["RNA"]],f=obj$sample_id)
}
message(dataset, "/",variant,": input ",nrow(counts)," x ",ncol(counts))
obj <- SCTransform(obj, assay="RNA", vst.flavor=if(targeted) NULL else "v2",
                   variable.features.n=if(targeted) 140L else 3000L,
                   seed.use=seed, verbose=FALSE)
if (variant=="ScaleData") {
  obj <- ScaleData(obj, assay="SCT", features=VariableFeatures(obj),verbose=FALSE)
}
dims <- if(targeted) 1:20 else 1:30
obj <- RunPCA(obj,features=VariableFeatures(obj),npcs=max(dims),seed.use=seed,verbose=FALSE)
reduction <- "pca"
if (variant=="RPCA") {
  obj <- IntegrateLayers(obj,method=RPCAIntegration,normalization.method="SCT",orig.reduction="pca",
                         new.reduction="integrated.rpca",dims=dims,verbose=FALSE)
  reduction <- "integrated.rpca"
}
obj <- FindNeighbors(obj,reduction=reduction,dims=dims,k.param=20,verbose=FALSE)
resolutions <- if(targeted) c(.35,.60,.90) else .30
write <- data.frame(unit_id=ids, sample_id=meta$sample_id, donor_id=meta$donor_id,
                    x=meta$x, y=meta$y, total_counts=meta$total_counts)
for (r in resolutions) {
  obj <- FindClusters(obj, algorithm=1, resolution=r, random.seed=seed, verbose=FALSE)
  write[[sprintf("louvain_%.2f",r)]] <- as.character(Idents(obj))
}
fwrite(write,file.path(out,"paper_style_assignments.tsv.gz"),sep="\t")
vars <- VariableFeatures(obj)
fwrite(data.frame(feature=vars),file.path(out,"embedding_features.tsv"),sep="\t")
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
message(dataset,"/",variant,": ",paste(sapply(write[grepl("^louvain",names(write))],function(x) length(unique(x))),collapse="/")," clusters")
