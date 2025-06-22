.libPaths()
# [1] "/home/data/t080553/R/x86_64-pc-linux-gnu-library/4.3"
# [2] "/refdir/Rlib"                                        
# [3] "/usr/local/lib/R/library" 

rm(list=ls())
options(stringsAsFactors = F) 

library(igraph)
library(clusterProfiler)
library(clustree)
library(cowplot)
library(cols4all)
library(colorblindcheck)
library(dplyr)
library(DOSE)
library(enrichplot)
library(EnhancedVolcano)
library(fgsea)
library(ggplot2)
library(ggalluvial)
library(ggstatsplot)
library(ggsci)
library(gridExtra)
library(gtable)
library(GSVA)
library(harmony)
library(kableExtra)
library(msigdbr)
library(Matrix)
library(org.Hs.eg.db)
library(patchwork)
library(pheatmap)
library(RColorBrewer)
library(stringr)
library(Seurat)
library(shinyjs)
library(tidyverse)
library(tinyarray)

############## 各个数据的读入并合并 ################
setwd("./01_RAW/")
sce1 <- readRDS("./gse155468.celltype.rds") 
table(sce1$group)
# 23331 features across 48128 samples

sce2 <- readRDS("./gse207784.celltype.rds")
sce2@meta.data[["group"]] <- sce2@meta.data[["disease"]]
sce2@meta.data[["celltype"]] <- sce2@meta.data[["celltype1"]]
table(sce2$group)
sce2@meta.data[["percent_mito"]] <- sce2@meta.data[["cellranger_percent_mito"]]
sce2@meta.data[["doublet_scores"]] <- sce2@meta.data[["cellranger_doublet_scores"]]
sce2@meta.data[["patients"]] <- sce2_1@meta.data[["donor_id"]]
# 36601 features across 71689

sce3 <- readRDS("./gse166676.gse237230.celltype.rds")
sce3@meta.data[["group1"]] <- sce3@meta.data[["group"]]
sce3@meta.data[["group"]] <- sce3@meta.data[["compare"]]
sce3@meta.data[["geo"]] <- 'GSE16667_GSE237230'
# 25172 features across 16105

sce4 <- readRDS("./gse213740.celltype.rds")
sce4@meta.data[["doublet_scores"]]  <- sce4@meta.data[["DF.double"]]
sce4@meta.data[["geo"]] <- 'GSE213740'
# 32325 features across 82531

sce5 <- readRDS("./gse222318.celltype.rds")
sce5@meta.data[["percent_mito"]] <- sce5@meta.data[["percent.mt"]]
sce5@meta.data[["group"]] <- sce5@meta.data[["Group1"]]
# 36601 features across 90218

sce6 <- readRDS("./gse165824.celltype.rds")
sce6@meta.data[["patients"]] <- sce6@meta.data[["donor_id"]]
# 33693 features across 54092

sce <- merge(sce1, y = c(sce2, sce3, sce4, sce5, sce6), 
                    add.cell.ids = c("gse155468", "gse207784", "gse166676_gse237230", 
                                     "gse213740", "gse222318", "gse165824"), 
                    project = "Merged_Sample")
sce
# 56591 features across 362763 samples

sce@meta.data[["celltype1"]] <- sce@meta.data[["celltype"]]
sce@meta.data$celltype1[sce@meta.data$celltype1 == "B cells"] <- "B cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Endothelial1"] <- "Endothelial"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Endothelial2"] <- "Endothelial"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Mesenchymal"] <- "Mesenchymal cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Mesenchymal stem cell"] <- "Mesenchymal cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Mast"] <- "Mast cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Mast cells"] <- "Mast cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Neuronal"] <- "Neuronal cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Mesothelial"] <- "Mesenchymal cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Neutrophil"] <- "Neuronal cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "T cells"] <- "T cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Smooth muscle cells"] <- "VSMC"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Smooth muscle cell"] <- "VSMC"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "VSMC1"] <- "VSMC"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "VSMC2"] <- "VSMC"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "VSMC3"] <- "VSMC"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Fibro-like macro"] <- "Fibro_like macro "
sce@meta.data$celltype1[sce@meta.data$celltype1 == "NK cells"] <- "NK cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Plasma cells"] <- "Plasma cell"
sce@meta.data$celltype1[sce@meta.data$celltype1 == "Dendritic cells"] <- "Dendritic cell"
table(sce@meta.data[["celltype1"]])

sce@meta.data[["group1"]] <- sce@meta.data[["group"]]
sce@meta.data$group1[sce@meta.data$group1 == "TAA"] <- "Thoracic aortic aneurysm"
sce@meta.data$group1[sce@meta.data$group1 == "AAA"] <- "Abdominal aortic aneurysm"
sce@meta.data$group1[sce@meta.data$group1 == "AD"] <- "Aortic dissection"
sce@meta.data$group1[sce@meta.data$group1 == "ascending aorta"] <- "Normal aorta"
sce@meta.data$group1[sce@meta.data$group1 == "descending aorta"] <- "Normal aorta"
sce@meta.data$group1[sce@meta.data$group1 == "Control"] <- "Normal aorta"
table(sce@meta.data[["group1"]]) 

sce$group1 <- factor(x = sce$group1, levels = c("Thoracic aortic aneurysm",
                                                "Abdominal aortic aneurysm",
                                                "Aortic dissection",
                                                "Normal aorta"))

saveRDS(sce, "./sce.rds")

DimPlot(sce.all, reduction = "umap", group.by = "celltype_refined", 
        # cols = c('#58A4C3', '#E39A35', '#53A85F', '#E4C755'),
        cols = my36colors,
        # cols = brewer.pal(8, name = "Set2"),
        # cols = brewer.pal(9, name = "Dark2"),
        # cols = brewer.pal(9, name = "Accent"),
        label = F)
ggsave(filename = './UMAP_group_labelF.pdf', width = 7, height = 5)


getwd()
setwd("../../02_Celltype/")
sce_all <- readRDS("./sce.celltype.rds")
sce1@reductions$pca <- NULL
sce1@reductions$tsne <- NULL
sce1@reductions$umap_naive <- NULL
sce1@reductions$harmony <- NULL
sce1@reductions$umap_harmony <- NULL
sce1@reductions$umap <- NULL

sce1@commands[["NormalizeData.RNA"]] <- NULL
sce1@commands[["FindVariableFeatures.RNA"]] <- NULL
sce1@commands[["ScaleData.RNA"]] <- NULL
sce1@commands[["RunPCA.RNA"]] <- NULL
sce1@commands[["RunUMAP.RNA.pca"]] <- NULL
sce1@commands[["Seurat..ProjectDim.RNA.harmony"]] <- NULL
sce1@commands[["FindClusters"]] <- NULL
sce1@commands[["FindNeighbors.RNA.harmony"]] <- NULL
sce1@commands[["RunUMAP.RNA.harmony"]] <- NULL
sce1@commands[["FindNeighbors.RNA.pca"]] <- NULL
sce1@commands[["RunTSNE"]] <- NULL

sce1@meta.data[["RNA_snn_res.0.4"]] <- NULL
sce1@meta.data[["RNA_snn_res.0.7"]] <- NULL
sce1@meta.data[["seurat_clusters"]] <- NULL
sce1@meta.data[["doublet_score"]] <- NULL
sce1@meta.data[["doublet_scores"]] <- NULL
sce1@assays[["RNA"]]@data <- matrix(nrow = 0, ncol = 0)

library(Seurat)
library(SeuratDisk)

# 提取原始计数数据
counts <- GetAssayData(sce_all, slot = "counts")
# 重新创建 RNA Assay，不包含 scale.data
sce1@assays[["RNA"]] <- CreateAssayObject(counts = counts)

SaveH5Seurat(sce1, filename = "seurat_obj.h5Seurat")
Convert("seurat_obj.h5Seurat", dest = "h5ad")

sce.all <- readRDS("./02_Celltype/sce.celltype.1.rds")
sce.ec <- readRDS("./03_Subtype/endo/sce1.subtype.rds")
sce.vsmc <- readRDS("./03_Subtype/vsmc/sce.msc.subtype.rds")
sce.fb <- readRDS("./03_Subtype/fibro/sce_FB.rds")

################## 配色选择 ################## 
mycol <- colorRampPalette(brewer.pal(12, "Paired"))(24)
cols = brewer.pal(9, name = "RdPu")
brewer.pal(9, name = "RdPu")
brewer.pal(9, name = "Blues")
library(scales)
pal= pal_npg("nrc")(10)
show_col(pal)
#配色方案
my36colors <- c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', 
                '#476D87', '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', 
                '#8C549C', '#CCC9E6', '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', 
                '#58A4C3', '#E4C755', '#F7F398', '#AA9A59', '#E63863', '#E39A35', 
                '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B', '#712820', '#DCC1DD', 
                '#CCE0F5', '#625D9E', '#585658', '#68A180', '#3A6963', '#968175')

col_celltype <- c('#E5D2DD', 
                  "#C7E9C0", "#A1D99B", "#74C476", "#41AB5D", "#238B45", "#006D2C", "#00441B",
                  '#C1E6F3', "#C6DBEF", "#9ECAE1", '#58A4C3', "#6BAED6", '#57C3F3', "#4292C6", "#2171B5", "#08519C",
                  '#F1BB72', '#F3B1A0', '#D6E7A3', '#CCC9E6', 
                  '#E0D4CA', '#E4C755', '#F7F398', '#AA9A59',
                  '#E59CC4', '#AB3282', "#FCC5C0", "#FA9FB5", "#F768A1", "#DD3497", "#AE017E", "#7A0177")
                  

################## 合并后的数据降纬聚类 ##################  
sce <- readRDS("./01_RAW/sce.rds")
# 56591 x 362152

# 检查数据的可用性
VlnPlot(sce, features = c("nFeature_RNA", "nCount_RNA", "percent_mito"), ncol = 1,
        group.by = "orig.ident",  cols = colorRampPalette(brewer.pal(12, "Paired"))(67))
# cols = brewer.pal(12,"Paired")[1:15]
ggsave(filename = "./QC_Vlnplot_feature_count_mito.pdf", width = 15, height = 30)

sce_h <- readRDS("./sce.rds")
sce_h <- NormalizeData(sce_h, normalization.method = "LogNormalize", scale.factor = 10000) 
sce_h <- FindVariableFeatures(sce_h, selection.method = "vst", nfeatures = 2000)
sce_h <- ScaleData(sce_h)
sce_h <- RunPCA(sce_h, features = VariableFeatures(object = sce_h))
ElbowPlot(sce_h, ndims=50)
dim.usage <- 25
sce_h <- FindNeighbors(sce_h, dims = 1:dim.usage) 
sce_h <- FindClusters(sce_h, resolution = 0.2) 
sce_h <- RunUMAP(sce_h, dims = 1:dim.usage) 
sce_h <- RunTSNE(sce_h, dims = 1:dim.usage)
sce_h
# 不进行批次矫正
sce_h <- RunUMAP(sce_h, reduction = "pca", dims = 1:25, 
                 reduction.name = "umap_naive", reduction.key = 'naiveUMAP_')
# 使用harmony进行批次矫正, 默认reduction = "pca"
# group.by.vars参数输入的是批次信息(group.by.vars = "group")
# reduction.save 是结果保存的名称
sce_h <- RunHarmony(sce_h, reduction = "pca", group.by = "orig.ident", reduction.save = "harmony")
sce_h <- RunUMAP(sce_h, reduction = "harmony", dims = 1:25, 
                 reduction.name = "umap_harmony", reduction.key = 'harmonyUMAP_')
p1 <- DimPlot(sce_h, reduction = "umap_naive", group.by = "orig.ident", 
              label = F, cols =  colorRampPalette(brewer.pal(12, "Paired"))(67)) 
p1_1 <- DimPlot(sce_h, reduction = "umap_harmony", group.by = "orig.ident", 
                label = F, cols = colorRampPalette(brewer.pal(12, "Paired"))(67))
p1+p1_1
ggsave(p1+p1_1, filename="./Dimplot_harmony_afterQC.pdf", width=20, height = 5)

################## step4: 降维聚类分群 ################## 
sce_c <- sce_h
sce_c@reductions[["umap"]] <- NULL
sce_c <- readRDS("./sce.harmony.rds")
ElbowPlot(sce_c, ndims = 50, reduction = "harmony")
### 测试dims 
# 先默认分辨率设置为resolution=0.2
# 15, 20, 25, 30, 35, 40
for (i in c(20, 25, 30)) {
  sce_c <- FindNeighbors(sce_c, reduction = "harmony", dims = 1:i) %>% FindClusters(resolution = 0.2)
  sce_c <- RunUMAP(sce_c, reduction = "harmony", dims = 1:i, reduction.name = 'umap_test', reduction.key = 'UMAP_')
  plot_i <- print(DimPlot(sce_c, reduction = "umap_test", label = TRUE, 
                          pt.size = 1, repel = TRUE, label.size = 5))
  plotname <- paste("plot_", i, sep = "")
  assign(plotname, plot_i)
  print(plot_i)
}
p <- plot_15 + plot_20 + plot_25 + plot_30 + plot_layout(ncol = 2)
ggsave(p, filename = "./dim.15-30_1.pdf", width = 10, height = 8)

saveRDS(sce_c, "./sce1.rds")
sce_c <- readRDS("./01_RAW/sce1.rds")
# 选择dims=25
sce_c <- FindNeighbors(sce_c, reduction = "harmony", dims = 1:25) %>% 
  FindClusters(resolution = 0.3)

### 测试resolution,设置不同的分辨率，观察分群效果 
# 设置一个随机种子，避免每次的图形是随机的
set.seed(123) 
sce_c <- FindNeighbors(sce_c, reduction = "harmony", dims = 1:25)
sce_c <- FindClusters(sce_c, resolution = seq(0.1,1.0,0.1))
### 多个分辨率的分群信息会保存在metadata中
clustree(sce_c@meta.data, prefix = "RNA_snn_res.")
ggsave(filename = "./clustree.pdf", width = 12, height = 10)

p0 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.1", label = T, repel = F, shuffle = T)
p1 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.2", label = T, repel = F, shuffle = T)
p2 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.3", label = T, repel = F, shuffle = T)
p3 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.4", label = T, repel = F, shuffle = T)
p4 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.5", label = T, repel = F, shuffle = T)
p5 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.6", label = T, repel = F, shuffle = T)
p6 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.7", label = T, repel = F, shuffle = T)
p7 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.8", label = T, repel = F, shuffle = T)
p8 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.0.9", label = T, repel = F, shuffle = T)
p9 <- DimPlot(sce_c, reduction = "umap", group.by = "RNA_snn_res.1", label = T, repel = F, shuffle = T)
p <- p0 + p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9 + plot_layout(ncol = 5)
ggsave(p, filename = "./RNA_snn_res.0.1_1.pdf", width = 25, height = 8) # 分辨率为0.4,"RNA_snn_res.0.4"

colnames(sce_c@meta.data)
# 删除一些RNA_snn_res
sce_c@meta.data <- sce_c@meta.data[, -which(colnames(sce_c@meta.data) 
                                        %in% c("RNA_snn_res.0.1", "RNA_snn_res.0.2", "RNA_snn_res.0.4", 
                                               "RNA_snn_res.0.5", "RNA_snn_res.0.6", "RNA_snn_res.0.7", 
                                               "RNA_snn_res.0.8", "RNA_snn_res.0.9", "RNA_snn_res.1"))]  

sce_c <- FindClusters(sce_c, resolution = 0.7)
table(sce_c$RNA_snn_res.0.7)

# 最终降纬参数：dim=25, res=0.3
sce_c@reductions$umap <- NULL
sce_c@reductions$umap_test <- NULL
sce_c <- RunUMAP(sce_c, reduction = "harmony", dims = 1:25, 
                 reduction.name = 'umap', reduction.key = 'UMAP_')

ncluster <- length(unique(sce_c[[]]$RNA_snn_res.0.7))  # 32
mycol <- colorRampPalette(brewer.pal(12, "Paired"))(ncluster)

# sce_c <- SetIdent(sce_c, value = "RNA_snn_res.0.3")
plot1 <- DimPlot(sce_c, reduction = "umap", cols = mycol, label = T, repel = F, shuffle = T)
plot1
ggsave(plot1, filename = "./UMAP_32clusters.pdf", width = 7, height = 6) 
plot2 <- DimPlot(sce_c, reduction = "umap", group.by = "orig.ident",
                 cols = colorRampPalette(brewer.pal(12, "Paired"))(14), label = F, repel = F, shuffle = T)
plot2
ggsave(plot2, filename = "./UMAP_GSM.pdf", width = 7, height = 6) 

sce.all <- subset(sce.all, subset = celltype_refined != "Fibroblast")
DimPlot(sce.all, reduction = "umap", group.by = "celltype_refined", 
        cols = col_celltype, 
        # cols = brewer.pal(9, name = "Set1"),
        # cols = brewer.pal(8, name = "Set2"),
        # cols = brewer.pal(9, name = "Dark2"),
        # cols = brewer.pal(9, name = "Accent"),
        label = F)
ggsave(filename = './UMAP_group_labelF_new.pdf', width = 7, height = 4.5)

plot3 <- DimPlot(sce_c, reduction = "umap", group.by = "group",
                 cols = brewer.pal(6, "Paired"), label = T, repel = F, shuffle = T) 
plot3
ggsave(plot3, filename = "./UMAP_disease_Control.pdf", width = 7, height = 6)
plot4 <- DimPlot(sce_c, reduction = "umap_final", group.by = "Group2",
                cols = brewer.pal(4,"Paired"), label = T, repel = F, shuffle = T) 
plot4

saveRDS(sce_c, "./sce_c.rds")

################## step5:检查常见分群情况 ################## 
genes_to_check = c(
  "CCL5", "TRBC2", "CD2", "CD3D", "IL32", "GZMK", 
  # T cell, "IL7R", "CXCR4", "CD52", "TRAC", 
  "LINC00926", "LTB",  "BANK1", "MS4A1",   
  # B cell, "CD79B", "LY9", "STAG3", "ARHGAP24",
  "PRF1", "CTSW", "CD7", "KLRC1",  "KLRD1", "XCL1",     
  # NK, "CMC1", "GNLY", "XCL2",
  # 'ARHGAP15', 'PTPRC', 'FYN', 'PARP8',    
  # Lymphocyte (T cell、B cell和NK cell)
  "C1QC", "CXCL2", "CXCL3", "C1QB", "C1QA", "IL1B", "CXCL8", 
  # MonoMacroDC,"HLA-DRA", "HLA-DPA1", "SELENOP", "CD74",
  "CD68", "CD163", "CD14", "FCGR3A", "C1QB", "CXCL2", "TFRC", "FCGR3A", 'F13A1', 'FMN1', 'RBM47', 'RBPJ',
  # Macro, "CD36",
  "CD68", "CD163", "CD14", "FCGR3A",  
  # Mono, "HLA-DRA", "CD36", "PDGFRA",
  'S100A8', 'S100A9',          # Neutrophil
  "ITGAX", 'KLRD1',     
  # DC, 'KLRD1', 'IFITM1', 'FLT3', 'CCR7', 'FLT3', 'CCR7',
  "MYH11", "TPM2", "TAGLN", "MYL9", "ACTA2", "MAP1B", "MYH10", 'LTBP1', 'PRKG1', 'ITGA8',
  # VSMC, "SPARC", 'LAMA2', 'KCNT2', 'MYH10', "PLN", "IGFBP2", 'DDAH1', 'CHSY3', 'SERPINE1', 'VCAN', 'CFH',
  # "CALD1", "MFGE8", "DSTN",'FN1',
  "C1R", "IGFBP6", "AEBP1", "COL1A2", "FN1", "LUM", "DCN", 'NEGR1', 'TSHZ2', 
  # Fibroblast, "MGP","GSN", 'KAZN', 'LAMA2',
  "CRISPLD2", "IGFBP5", "C11orf96",  
  # Mesenchymal,"MT2A", "ADIRF", "MT1M","PLAC9", 'WWC1', 'RBFOX1', 'PRG4',  "NDUFA4L2", 'C3', 
  "ADGRL4", "SPRY1", "AQP1", "PECAM1", "VWF", 'ABLIM1', 'PTPRM', 'ST6GALNAC3', 'LDB2',
  # EC,"SPARCL1", "GNG11", 'SEMA3A',  'STOX2', 'PITPNC1', 'PKHD1L1', "CAVIN2", "IGFBP4", "IFI27", 
  # Adipocyte, 'PDE3B', 'GHR', 'PPARG', 'ACACB',
  # Plasma, "QPCT", "SSR4", "SEC11C", "FKBP11", "PRDX4",  "MZB1", 
  'EBF1', 'SLIT3', 'INPP4B', 'CRISPLD2',    
  # Pericyte, "IGHA1",
  "RGS13", "VWA5A", "IL1RL1", "KIT", "HPGD", "HPGDS", "GATA2", 
  # Mast cell,"LAPTM4A", "LTC4S", "MLPH",
  # Immune cells, 'DCC', 'ST6GAL1', 'RALGPS2',  'SEL1L3', 
  'SLC35F1', 'SORCS1', 'CADM2', 'NRXN1'
  # Neuronal
)
genes_to_check <- unique(genes_to_check)
th <- theme(axis.text.x = element_text(angle = 60, hjust=1)) 
# th=theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust=0.5))
p_all_markers <- DotPlot(sce_c, features = genes_to_check, assay='RNA',
                         cols = c("#F7FBFF", "#08519C")) + th + coord_flip()
p_all_markers
ggsave(p_all_markers, filename = "./markers_cluster.pdf", width = 10, height = 18)

### 定义细胞亚群
celltype=data.frame(ClusterID=0:31, celltype= 0:31) 
#定义细胞亚群 
celltype[celltype$ClusterID %in% c(3,4,10,13,29),2]='VSMC'
celltype[celltype$ClusterID %in% c(5,11,24,31),2]='VSMC and Mesenchymal'
celltype[celltype$ClusterID %in% c(2,8,27,28),2]='Fibroblast'
celltype[celltype$ClusterID %in% c(6,9),2]='Macrophage'
celltype[celltype$ClusterID %in% c(0,17,19,30),2]='Monocyte and Neutrophil'
celltype[celltype$ClusterID %in% c(7,26),2]='Endothelial'
celltype[celltype$ClusterID %in% c(12,22),2]='NK cell'
celltype[celltype$ClusterID %in% c(15),2]='B cell'
celltype[celltype$ClusterID %in% c(1,14,21,25),2]='T cell' 
celltype[celltype$ClusterID %in% c(16),2]='Pericyte'
celltype[celltype$ClusterID %in% c(23),2]='Neuronal cell'
celltype[celltype$ClusterID %in% c(18),2]='Mast cell'
celltype[celltype$ClusterID %in% c(20),2]='Fibro_like macro'
table(celltype$celltype)

sce_c@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  sce_c@meta.data[which(sce_c@meta.data$RNA_snn_res.0.7 == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(sce_c@meta.data$celltype)
sce_c <- SetIdent(sce_c, value = sce_c@meta.data[["celltype"]])

setwd("../02_Celltype/")
saveRDS(sce_c, "./sce.celltype.rds")
th <- theme(axis.text.x = element_text(angle = 45, hjust=1)) 
p_all_markers <- DotPlot(sce_c, features = genes_to_check, cols = c("#F7FBFF", "#08519C"),
                         assay='RNA' ,group.by = 'celltype' ) + coord_flip() + th
p_all_markers
ggsave(p_all_markers, filename = "./markers_celltype.pdf", width = 10, height = 15)

my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3',
               '#476D87', '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A',
               '#8C549C', '#9FA3A8', '#E0D4CA', '#5F3D69', '#6778AE', '#91D0BE',
               '#C1E6F3', '#B53E2B', '#712820', '#DCC1DD', '#C5DEBA', '#625D9E',
               '#58A4C3', '#E4C755', '#F7F398', '#AA9A59', '#E63863', '#E39A35', 
               '#CCE0F5', '#CCC9E6', '#68A180', '#3A6963', '#968175', '#585658')

library(scCustomize)
pdf("./markers_celltype_clustered.pdf", width = 10.5, height = 13.5)
Clustered_DotPlot(seurat_object = sce.all,                   
                  colors_use_exp = c("#F7FBFF", "#08519C"),
                  #c('#330066','#336699','#66CC66','#FFCC33'),
                  colors_use_idents =my36colors,                  
                  features = genes_to_check,
                  row_label_size = 12,
                  column_label_size = 12,
                  legend_label_size = 12,
                  legend_title_size = 12) 
dev.off()

mycol <- colorRampPalette(brewer.pal(12, "Paired"))(13)
# 分别展示两组的UMAP聚类图
table(sce_c@meta.data$group)
DimPlot(sce_c, reduction = "umap", split.by = "group", cols = brewer.pal(4, "Set2"), label = F)
ggsave(filename = './UMAP_disease_Con_samples_split_labelF.pdf', width = 23, height = 5)

DimPlot(sce_c, reduction = "umap", split.by = "geo", cols = mycol, label = F)
ggsave(filename = './UMAP_GEO_split_labelF.pdf', width = 20, height = 5)

p_tsne <- DimPlot(sce_c, reduction = "tsne", label = F, cols = mycol, label.box = F)
p_tsne
ggsave(p_tsne, filename = "./TSNE_by_celltype_labels.pdf", width = 8, height = 6)

p_umap <- DimPlot(sce_c, reduction = "umap", label = T, cols = mycol, label.box = F)
p_umap
ggsave(p_umap, filename = "./UMAP_by_celltype_labels.pdf", width = 8, height = 6)

umap <- data.frame(sce_c@reductions$umap@cell.embeddings) %>% cbind(cell_type = sce_c@meta.data[["celltype"]])
colnames(umap) <- c("UMAP_1", "UMAP_2", "cell_type")
df.m=umap[,c(1:3)] 
#获取文本注释坐标
df.m <- df.m %>%
  group_by(cell_type) %>%
  summarise(UMAP_1 = median(UMAP_1),UMAP_2 = median(UMAP_2))
library(tidydr)
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3',
               '#476D87', '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A',
               '#8C549C', '#9FA3A8', '#E0D4CA', '#5F3D69', '#6778AE', '#91D0BE',
               '#C1E6F3', '#B53E2B', '#712820', '#DCC1DD', '#C5DEBA', '#625D9E',
               '#58A4C3', '#E4C755', '#F7F398', '#AA9A59', '#E63863', '#E39A35', 
               '#CCE0F5', '#CCC9E6', '#68A180', '#3A6963', '#968175', '#585658')

mycols <- c('VSMC and Mesenchymal' = '#E5D2DD',
               'Macrophage' = '#53A85F',
               'Monocyte and Neutrophil' = '#F1BB72',
               'T cell' = '#F3B1A0',
               'Endothelial' = '#D6E7A3',
               'NK cell' = '#57C3F3',
               'Fibroblast' = '#476D87',
               'Fibro_like macro' = '#E95C59',
               'VSMC' = '#E59CC4',
               'Neuronal cell' = '#AB3282',
               'Mast cell' = '#23452F',
               'B cell' = '#BD956A',
               'Pericyte' = '#8C549C')

new_order <- c("B cell", "EC0", "EC1", "EC2", "EC3", "EC4", "EC5", "EC6",
               "FB0", "FB1", "FB2", "FB3", "FB4", "FB5", "FB6", "FB7", "FB8",
               "Fibro_like macro", "Fibroblast", "Macrophage", "Mast cell", "Monocyte and Neutrophil",
               "Neuronal cell", "NK cell", "Pericyte", "T cell", 
               "MSC", "VSMC0", "VSMC1", "VSMC2", "VSMC3", "VSMC4", "VSMC5")
sce.all$celltype_refined <- factor(sce.all$celltype_refined, levels = new_order)


p1 <- ggplot(umap, aes(x= UMAP_1 , y = UMAP_2 ,col = cell_type)) +
  geom_point(size = 0.5,shape=16) +
  scale_color_manual(values = mycols) + 
  # colorRampPalette(brewer.pal(12, "Paired"))(9)
  theme_classic() + theme_dr() +
  theme(panel.grid =element_blank(),    # 网格线
        panel.border = element_blank(), # 边框
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank()) +
  labs(x='UMAP1', y='UMAP2')+
  # ggrepel::geom_label_repel(aes(label = cell_type), data = df.m,
  #                           size = 4, label.size = 0.5, segment.color = NA) + 
  theme(legend.position = "none")
p1
ggsave(p1, filename = './UMAP_by_celltype_final.pdf', width = 5, height = 5)

# 鉴定marker基因
sample.markers <- FindAllMarkers(sce_c, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
saveRDS(sample.markers, "./celltype_markers.Rdata")
top10 <- sample.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
# 保存每个cluster top10的marker基因
top10_table <- unstack(top10, gene ~ cluster)
names(top10_table) <- gsub("X", "cluster", names(top10_table))
write.csv(file="./top10_marker_genes_celltype.csv", top10_table, row.names=F)

################## 保存每一个celltype到单独的Seurat ##################
setwd("../03_Subtype/")
# sce <- readRDS("./02_Celltype/sce.celltype.group.rds")
unique_idents <- unique(sce@active.ident)
unique_idents
seurat_list <- list()
for (ident in unique_idents) {
  seurat_list[[ident]] <- subset(sce, idents = ident)
}

VSMC_Mesenchymal_sce <- seurat_list[["VSMC and Mesenchymal"]]
saveRDS(VSMC_Mesenchymal_sce, file = "VSMC_Mesenchymal_sce.rds")
VSMC_Mesenchymal_sce

Endothelial_sce <- seurat_list[["Endothelial"]]
saveRDS(Endothelial_sce, file = "Endothelial_sce.rds")
Endothelial_sce

Fibroblast_sce <- seurat_list[["Fibroblast"]]
saveRDS(Fibroblast_sce, file = "Fibroblast_sce.rds")
Fibroblast_sce 

VSMC_sce <- seurat_list[["VSMC"]]
saveRDS(VSMC_sce, file = "VSMC_sce.rds")
VSMC_sce

