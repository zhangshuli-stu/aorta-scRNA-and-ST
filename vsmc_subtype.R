.libPaths()

rm(list=ls())
options(stringsAsFactors = F) 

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
library(CytoTRACE2)

################## 配色选择 ################## 

mycol <- colorRampPalette(brewer.pal(12, "Paired"))(ncluster)
cols = brewer.pal(9, name = "RdPu")

library(scales)
pal <- pal_npg("nrc")(10)
show_col(pal)
my36colors <- c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', 
                '#476D87', '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', 
                '#8C549C', '#585658', '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', 
                '#58A4C3', '#E4C755', '#F7F398', '#AA9A59', '#E63863', '#E39A35', 
                '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B', '#712820', '#DCC1DD', 
                '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963', '#968175')

my12colors <- c("#476D87", "#D9AB42","#A35E47","#0F4C3A","#563F2E","#78C2C4",
                "#C73E3A", "#B47157","#2B5F75","#712820",'#585658','#968175')

vsmc_sub_col <- c("#D51F25", "#272E6A", "#1F8A42", "#89288F", 
                  "#F47D2C", "#FEE502", "#8A9FD1")

######################### VSMC ##########################
setwd("./03_Subtype/vsmc/")
sce <- readRDS("./sce.vsmc.RDS")
sce1 <- sce
# 重新降维聚类分群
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

sce1 <- NormalizeData(sce1, normalization.method = "LogNormalize", scale.factor = 10000) 
sce1 <- FindVariableFeatures(sce1)
sce1 <- ScaleData(sce1, vars.to.regress = "percent_mito")
sce1 <- RunPCA(sce1, features = VariableFeatures(object = sce1))
sce1 <- RunUMAP(sce1, reduction = "pca", dims = 1:10, 
                reduction.name = "umap_naive", reduction.key = 'naiveUMAP_')
sce1 <- RunHarmony(sce1, reduction = "pca", group.by.vars = "orig.ident", 
                   reduction.save = "harmony")
sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:30, 
                reduction.name = "umap_harmony", reduction.key = 'harmonyUMAP_')
p1 <- DimPlot(sce1, reduction = "umap_naive", group.by = "orig.ident", raster=FALSE,
              label=F, cols = colorRampPalette(brewer.pal(12, "Paired"))(67)) # cols = brewer.pal(12,"Paired")[1:8]
p1_1 <- DimPlot(sce1, reduction = "umap_harmony", group.by = "orig.ident", raster=FALSE,
                label=F, cols = colorRampPalette(brewer.pal(12, "Paired"))(67))
p1+p1_1
ggsave(p1+p1_1, filename="./Dimplot_harmony_afterQC_0422.pdf", width=20, height = 5)

ElbowPlot(sce1, ndims = 50, reduction = "harmony") # 20看起来就行

for (i in c(15, 20, 25, 30, 35, 40)) {
  sce1 <- FindNeighbors(sce1, reduction = "harmony", dims = 1:i) %>% FindClusters(resolution = 0.2)
  sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:i)
  plot_i <- print(DimPlot(sce1, reduction = "umap", label = TRUE, pt.size = 1, repel = TRUE, label.size = 5))
  plotname <- paste("plot_", i, sep = "")
  assign(plotname, plot_i)
  print(plot_i)
}
p <- plot_15 + plot_20 + plot_25 + plot_30 + plot_35 + plot_40  + plot_layout(ncol = 3)
ggsave(p, filename = "./dim.15-40.pdf", width = 15, height = 8)
set.seed(123) 
sce1 <- FindNeighbors(sce1, reduction = "harmony", dims = 1:30)
saveRDS(sce1, "./sce1.vsmc.rds")
sce1 <- readRDS("./sce1.vsmc.rds")
sce1 <- FindClusters(sce1, resolution = seq(0.1, 0.8, 0.1))
clustree(sce1@meta.data, prefix = "RNA_snn_res.")
ggsave(filename = "./clustree.pdf", width = 10, height = 10)
p0 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.1", label = T, repel = F, shuffle = T)
p1 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.2", label = T, repel = F, shuffle = T)
p2 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.3", label = T, repel = F, shuffle = T)
p3 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.4", label = T, repel = F, shuffle = T)
p4 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.5", label = T, repel = F, shuffle = T)
p5 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.6", label = T, repel = F, shuffle = T)
p6 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.7", label = T, repel = F, shuffle = T)
p7 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.8", label = T, repel = F, shuffle = T)
p <- p1 + p2 + p3 + p4 + p5 + p6 + p7 + plot_layout(ncol = 4)
p
ggsave(p, filename = "./RNA_snn_res.0.1-0.8.pdf", width = 20, height = 8) # 分辨率选0.3,"RNA_snn_res.0.3"，删除其余的RNA_snn_res
sce1@meta.data <- sce1@meta.data[,-which(colnames(sce1@meta.data) %in% 
                                           c("RNA_snn_res.0.3", "RNA_snn_res.0.4", 
                                             "RNA_snn_res.0.5", "RNA_snn_res.0.6", 
                                             "RNA_snn_res.0.7", "RNA_snn_res.0.8",
                                             "RNA_snn_res.0.1"))]
sce1 <- FindClusters(sce1, resolution = 0.3)
colnames(sce1@meta.data)
table(sce1$RNA_snn_res.0.2)
colnames(sce1@meta.data)
# 最终降纬参数：dim=30, res=0.3
sce1 <- FindNeighbors(sce1, reduction = "harmony", dims = 1:30)
table(sce1@meta.data$seurat_clusters)
sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:30)
sce1 <- RunTSNE(sce1, reduction = "harmony", dims = 1:30)
sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:30, 
                 reduction.name = 'umap', reduction.key = 'UMAP_')

sel.clust = "RNA_snn_res.0.3"
sce1 <- SetIdent(sce1, value = sel.clust)
table(sce1@active.ident) 
saveRDS(sce1, "./vsmc.rds")

library(DoubletFinder)
library(dplyr)

sweep.res.list <- paramSweep(sce1, PCs=1:30, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn <- find.pK(sweep.stats) #可以看到最佳参数的点
ggplot(bcmvn, aes(x = as.numeric(as.character(pK)), y = BCmetric)) +
  geom_point() +
  geom_line() +
  theme_minimal() +
  labs(title = "pK Selection", x = "pK", y = "BCmvn")
# 最佳参数约为0.12
mpK <- as.numeric(as.vector(bcmvn_pbmc$pK[which.max(bcmvn_pbmc$BCmetric)]))

# 期望doublet数量
homotypic.prop <- modelHomotypic(sce1@meta.data$seurat_clusters) #可使用注释好的细胞类型
Doubletrate <- 0.075
nExp_poi <- round(Doubletrate*ncol(sce1)) # 2943
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))

#使用nExp = nExp_poi和nExp = nExp_poi.adj,分别进行doublets鉴定，以便后续确定哪些细胞是Doublet-Low/High Confidience
dim.usage = 30
data <- doubletFinder(sce1, PCs = 1:dim.usage, pN = 0.25, pK = 0.12, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
# colnames(data@meta.data)[ncol(data@meta.data)] = "doublet_low"
DimPlot(data, group.by="DF.classifications_0.25_0.12_2934", reduction = "umap",
        cols=c("red","#1bb3b6"), pt.size=0.8) + ggtitle("DoubletFinder")
data <- doubletFinder(sce1, PCs = 1:dim.usage, pN = 0.25, pK = 0.12, nExp = nExp_poi.adj, reuse.pANN = FALSE, sct = FALSE)
colnames(data@meta.data)[ncol(data@meta.data)] = "doublet_high"
DimPlot(data, group.by="doublet_high", reduction = "umap",
        cols=c("red","#1bb3b6"), pt.size=0.8) + ggtitle("DoubletFinder")
ggsave("./DoubleFinder_umap.pdf", width = 6, height = 5.5)
table(sce_h@meta.data[["DF.classifications_0.25_0.08_6303"]])
sce_h

singlet_sce_h <- subset(sce_h, subset = DF.classifications_0.25_0.08_6303 == "Singlet")
colnames(singlet_sce_h@meta.data)[colnames(singlet_sce_h@meta.data) == "DF.classifications_0.25_0.08_6303"] <- "DF.double"
saveRDS(singlet_sce_h, "./sce.singlet.rds")

# PLOT
length(unique(sce1[[]]$RNA_snn_res.0.3))
DimPlot(sce1, reduction = "tsne", 
        cols = colorRampPalette(brewer.pal(9, "Set1"))(12), raster=FALSE,
        label = T, repel = F, shuffle = T)

DimPlot(sce3, reduction = "umap", 
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13), raster=FALSE,
        label = T, repel = F, shuffle = T)

DimPlot(sce1, reduction = "umap",  group.by = "group1",
        cols = brewer.pal(9, name = "Set1"), raster=FALSE,
        label = T, repel = F, shuffle = T)

sce_raw$celltype1 <- sce1@meta.data[["celltype"]]
DimPlot(sce_raw, reduction = "umap_naive", group.by = "celltype1",
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)

DimPlot(sce, reduction = "umap", split.by = "group1", cols = vsmc_sub_col,
        # cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = F, repel = F, shuffle = T, ncol = 4)
ggsave(filename = "./aorta_SMC_cells_umap_group_split4.pdf", width = 14, height = 4) 
# ggsave(filename = "./aorta_SMC_cells_umap_group_split.pdf", width = 20, height = 5) 

DimPlot(sce3, reduction = "umap", cols = vsmc_sub_col, label = T, raster=FALSE, pt.size = 1) +
  # 
  #  cols = my36colors,
  labs(x = "UMAP_1", y = "UMAP_2",title = "Smooth muscle cell") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
ggsave(filename = "./aorta_SMC_cells_umap_final.pdf", width = 4.8, height = 4) 

sample.markers <- FindAllMarkers(sce1, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
saveRDS(sample.markers, "./subcelltype_markers_1.Rdata")
top10 <- sample.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
# 保存每个cluster top10的marker基因
top10_table <- unstack(top10, gene ~ cluster)
names(top10_table) <- gsub("X", "cluster", names(top10_table))
write.csv(file="./top10_marker_genes_Endothelial.csv", top10_table, row.names=F)

genes_to_check <- c(
  "MYH11", "CNN1", "TAGLN", "MYL9",  # Contractile: VSMC0 
  "ACTA2", "ROCK1",  "NOTCH3", "FABP4", "CCND1", #  "EBF2",
  "PDGFRB", "COL1A1", "COL1A2", "COL3A1", "COL8A1", "DCN",  # Fibroblast like: VSMC2
  "MMP2",   
  "LUM", "CLU", "VCAN", "FN1", "LTBP2", "AEBP1", # Myofibroblast
  "MYH10", "TPM2", "MAP1B", "MYH11", "CALD1", "FTH1",  # Proliferating VSMC1
  "GAS6", "IGFBP2", "MGP", "FTH1", "SPARC", "TPM2",   # Proliferating VSMC2
  "TPM4", "NEAT1", "GPC6", "ELN", "SPARC", "THY1", "CD44",   # Msenchymal-like VSMCs, "CD105", "NT4E",  "CASP3",
  "CD68", "LGALS3",            # Macrophage-like VSMCs
  "FOS", "ATF3", 
  "AQP1", "JUN", "JUNB", "C11orf96", "EGR1", "KLF10", "DUSP1", # Stressed VSMCs 
  "CD3D", "CD3G", "CD34",          # T-cell-like VSMCs
  "CXCR4", "CCL4", "CCL5", "IL32", # Inflammatory1
  "NFKB1", 
  "FBLN1",  "SERPINF1",
  "ADAMTS1", "CRISPLD2", "CHRDL1", "CCL19", "CCL2", 
  "IGFBP5"
)  

# genes_to_check <- c('ERG', 'KDR', 'TOP2A', 'COL1A1')
genes_to_check <- rev(unique(genes_to_check))

th <- theme(axis.text.x = element_text(angle = 60, hjust=1)) 
DotPlot(sce1, features = unique(genes_to_check)) + coord_flip() + th +
  scale_color_gradientn(colours = c("#053061", "#4393C3", "#F7F7F7", "#D6604D", "#67001F"))

ggsave(filename = "./human_aorta_vsmc_marker_cluster_0423.pdf", width = 7, height = 14) 

sce <- SetIdent(sce, value = "RNA_snn_res.0.2")
celltype <- data.frame(ClusterID=0:11, celltype= 0:11) 

#定义细胞亚群 
celltype[celltype$ClusterID %in% c(0,9,10,11),2]='VSMC0'
celltype[celltype$ClusterID %in% c(1),2]='VSMC1'
celltype[celltype$ClusterID %in% c(2,8),2]='VSMC2'
celltype[celltype$ClusterID %in% c(3),2]='VSMC3'
celltype[celltype$ClusterID %in% c(4,7),2]='VSMC4'
celltype[celltype$ClusterID %in% c(5),2]='SMC'
celltype[celltype$ClusterID %in% c(6),2]='VSMC5'

table(celltype$celltype)

sce@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  sce@meta.data[which(sce@meta.data$RNA_snn_res.0.2
                       == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(sce@meta.data$celltype)

levels_order <- c("VSMC0", "VSMC1", "VSMC2", "VSMC3", 
                  "VSMC4", "MSC", "VSMC5")  # , "VSMC7", "VSMC8"
sce3@meta.data[["celltype"]] <- factor(sce3@meta.data[["celltype"]], 
                                        levels = levels_order)
sce3 <- SetIdent(sce3, value = "celltype")
saveRDS(sce1, "./sce.msc.subtype.rds")

used_clusters <- names(which(table(sce1$RNA_snn_res.0.2) > 0))
sce1 <- subset(sce1, subset = RNA_snn_res.0.2 %in% used_clusters)
sce1$RNA_snn_res.0.2 <- factor(sce1$RNA_snn_res.0.2)


######### easybio 亚群注释测试 ##########
library(easybio)
sample.markers <- FindAllMarkers(sce)
marker <- matchCellMarker2(marker = sample.markers, n = 50, spc ='Human')[, head(.SD,2), by=cluster]
plotPossibleCell(marker)

######### Contraction and Synthesis score ##########
gene_list <- read.csv("./Contraction and Synthesis gene.csv")
contraction_genes <- gene_list$Contraction
synthesis_genes <- gene_list$Synthesis[1:23]
contraction_genes <- contraction_genes[contraction_genes %in% rownames(sce)]
synthesis_genes <- synthesis_genes[synthesis_genes %in% rownames(sce)]
sce <- AddModuleScore(sce, features = list(Contraction = contraction_genes), name = "ContractionScore")
sce <- AddModuleScore(sce, features = list(Synthesis = synthesis_genes), name = "SynthesisScore")
VlnPlot(sce, features = c("ContractionScore1", "SynthesisScore1"), group.by = "RNA_snn_res.0.3", pt.size = 0.5)

library(ggplot2)
scores <- data.frame(
  CellType = sce@meta.data$celltype,
  ContractionScore = sce@meta.data$ContractionScore1,
  SynthesisScore = sce@meta.data$SynthesisScore1
)

ggplot(scores, aes(x = CellType, y = ContractionScore, fill = CellType)) +
  scale_fill_manual(values = vsmc_sub_col) +   
  # geom_boxplot() +
  # geom_violin() + 
  geom_violin(alpha = 0.7, color = NA) +  # 小提琴图
  geom_boxplot(width = 0.2, alpha = 0.9, outlier.shape = NA, color = "black") +  # 箱线图
  theme_bw() +
  # labs(title = "Contraction Score across VSMC Subtypes") +
  theme(panel.grid = element_blank(),
        axis.title=element_text(size=14,color="black"), # x,y轴名设置
        axis.text = element_text(size=14,color="black"), # x,y轴文本设置
        axis.text.x = element_text(size=14, angle = 60, vjust = 1, hjust = 1),
        panel.border = element_rect(color = "black", size = 1)) 
ggsave("violin_plot_con_score.pdf", height = 4.5, width = 6)

ggplot(scores, aes(x = CellType, y = SynthesisScore, fill = CellType)) +
  scale_fill_manual(values = vsmc_sub_col) +   
  # geom_boxplot() +
  # geom_violin() + 
  geom_violin(alpha = 0.7, color = NA) +  # 小提琴图
  geom_boxplot(width = 0.2, alpha = 0.9, outlier.shape = NA, color = "black") +  # 箱线图
  theme_bw() +
  # labs(title = "Contraction Score across VSMC Subtypes") +
  theme(panel.grid = element_blank(),
        axis.title=element_text(size=14,color="black"), # x,y轴名设置
        axis.text = element_text(size=14,color="black"), # x,y轴文本设置
        axis.text.x = element_text(size=14, angle = 60, vjust = 1, hjust = 1),
        panel.border = element_rect(color = "black", size = 1)) 
ggsave("violin_plot_syn_score.pdf", height = 4.5, width = 6)

DimPlot(sce, reduction = "tsne", 
        cols = vsmc_sub_col,
        label = F, repel = F, shuffle = T)
ggsave(filename = './tsne_subtype.pdf', width = 5.5, height = 4.7)

DimPlot(sce, reduction = "umap", # group.by = "celltype1",
        cols = vsmc_sub_col,
        label = F, repel = F, shuffle = T)
ggsave(filename = './umap_subtype.pdf', width = 5.5, height = 4.7)

DimPlot(sce, reduction = "umap", split.by = "group1",
        cols = vsmc_sub_col,
        label = F, repel = F, shuffle = T)
ggsave(filename = './umap_split.pdf', width = 16, height = 5)

DimPlot(sce, reduction = "umap", cols = vsmc_sub_col, label = T, pt.size = 1) +
  labs(x = "UMAP_1", y = "UMAP_2",title = "VSMC") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
ggsave(filename = "./aorta_vsmc_subtype_umap.pdf", width = 4.8, height = 4) 

DimPlot(sce, reduction = "tsne", group.by = "celltype", label = T, pt.size = 1,
        cols = vsmc_sub_col) +
  labs(x = "tSNE_1", y = "tSNE_2",title = "VSMC") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
ggsave(filename = "./aorta_vsmc_subtype_tsne.pdf", width = 4.6, height = 4)

library(scRNAtoolVis)
library(scCustomize)

featurePlot(object = sce,
            genes =  c("VWF", "PECAM1", "VIM", "PGF", 
                       "CDH5", "ICAM2", "ICAM1", "TIE1", "POSTN"),
            quantile.val = 1,
            nrow = 2,ncol = 5, add.corArrow = T)

gene <- c("VWF", "PECAM1", "VIM", "PGF", 
          "CDH5", "ICAM2", "ICAM1", "TIE1", "POSTN")
i=1
plots=list()
for (i in 1:length(gene)){
  plots[[i]]=FeaturePlot_scCustom(seurat_object = sce, reduction = "umap",
                                  # colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
                                  # colors_use = viridis_magma_dark_high,
                                  # colors_use = brewer.pal(9, name = "RdPu"),
                                  colors_use = colorRampPalette(c("#FFF7F3", "#F768A1", "#49006A"))(50),
                                  features = gene[i]) + NoAxes() #+ NoLegend()+
    # theme(panel.border = element_rect(fill = NA,color = "black",
    #                                   size=1.0,linetype = "solid"))
}
library(patchwork)
p <- wrap_plots(plots, ncol = 5)
p
dev.off()


FeaturePlot(sce1, features = c('COL6A1', 'COL1A1', 'VIM', 'TIMP1', 'ACTA2', 'RBP1', 'HTRA1', 'MGP', 'BGN', 'IGFBP5'), reduction = "umap",
            ncol = 5, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))

VlnPlot(sce, features = c("SGCD"),
        pt.size=0, cols=vsmc_sub_col) + theme(legend.position = "none") 

VlnPlot(sce1, features = featureplot_gene, ncol = 5,
        pt.size=0, cols=endo_sub_col) + theme(legend.position = "none") 

FeaturePlot(sce1, features = featureplot_gene, reduction = "umap",
            ncol = 5, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))

library(viridis)
library(scCustomize)
featureplot_gene <- c("EFNB2", "RGCC", "ICAM2", "SEMA3C", "PROX1", 
                      "LYVE1", "SELP", "PAM", "LAMA2", "ELN",
                      "BMX", "EDN1")
i=1
plots=list()
for (i in 1:length(gene)){
  plots[[i]]=FeaturePlot_scCustom(seurat_object = sce1, reduction = "umap",
                                  colors_use = viridis_magma_dark_high,
                                  features = gene[i])+NoLegend()+NoAxes()+
    theme(panel.border = element_rect(fill = NA,color = "black",
                                      size=1.0,linetype = "solid"))
}
library(patchwork)
p <- wrap_plots(plots, ncol = 3)
p
ggsave(p,file="featureplot2.pdf",width = 8,height = 6)

FeaturePlot(sce1, features = c("NR2F2", "VCAM1", "ACKR1", "SELP"), reduction = "umap",
            ncol = 2, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))
VlnPlot(sce1, features = c("NR2F2", "VCAM1", "ACKR1", "SELP"), 
        pt.size=0, cols=endo_sub_col) + theme(legend.position = "none") 

FeaturePlot(sce1, features = c("CXCR4", "APLNR", "GJA5", "ACKR1", "CA4", "PROX1",
                               "CDH5", "GSN", "TYROBP",
                               "GJA5", "PDPN", "MKI67",
                               "FLT1", "GJA5", "FBLN5", "LTBP4",
                               "ACKR1", "SELP", "VCAM1", "CA4",
                               "FCN3", "EDN1", "EMCN", "ESM1", "ANGPT2",
                               "COL1A1", "COL6A1", "ACTA2", "IGFBP5",
                               "PECAM1", "CDH5", "CLDN5",
                               "ACKR1", "SELE", "RAMP3"), reduction = "umap",
            ncol = 3, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))

FeaturePlot(sce1, features = c("ICAM2", "ICAM1"), reduction = "umap",
            ncol = 2, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))
ggsave("./ICAM1_ICAM2.pdf", width = 8.5, height = 4)
VlnPlot(sce1, features = c("ICAM2", "ICAM1"), 
        pt.size=0,
        cols=endo_sub_col) + theme(legend.position = "none")
ggsave("./ICAM1_ICAM2.pdf", width = 8.5, height = 4)

FeaturePlot(sce1, features = c("ICAM2", "ICAM1"), reduction = "umap",
            ncol = 1, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))
ggsave("./Vlnplot_SELP.pdf", width = 4.5, height = 4)
VlnPlot(sce1, features = c("SELP"), 
        # stack=T, 
        pt.size=0,
        cols=endo_sub_col) + theme(legend.position = "none") 
ggsave("./Vlnplot_SELP.pdf", width = 4.5, height = 4)

FeaturePlot(sce1, features = c("PROX1", "LYVE1"), reduction = "umap",
            ncol = 2, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))
ggsave("./EC5_PROX1_LYVE1.pdf", width = 8.5, height = 4)

FeaturePlot(sce1, features = c("SEMA3C"), reduction = "umap",
            ncol = 1, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))
ggsave("./EC9_SEMA3C.pdf", width = 4.5, height = 4)

sample.markers <- FindAllMarkers(sce, only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
save(sample.markers, file = "sample.markers.Rdata")
load("./sample.markers.Rdata")
top5 <- sample.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
top20 <- sample.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)
top20_table <- unstack(top20, gene ~ cluster)
names(top20_table) <- gsub("X", "cluster", names(top20_table))
write.csv(top20_table, file = "./top20_marker_genes.csv", row.names=F)

library(scRNAtoolVis)
jjVolcano(diffData = sample.markers,
          tile.col = vsmc_sub_col,
          # log2FC.cutoff = 0.5,
          # col.type = "adjustP",
          # tile.col = endo_sub_col,
          aesCol = c("#66C2A5", "#F46D43"),
          # aesCol = c('purple','orange'),
          # aesCol = c("#8BB399", "#E1BB74"),
          # aesCol = c("#676C44",  "#E7CEC7"),
          celltypeSize = 4,
          topGeneN = 5)  #+ ylim(-5,8)
ggsave(filename = "./volcano_sub_celltype_top5gene.pdf", width = 9.5, height = 8)

library("scales")
library(ggsci)
mycol <- pal_npg()(8)
averageHeatmap(object = sce, markerGene = genes_to_check
               # htCol = c("#DFC27D", "white", "#35978F"),
               # myanCol = mycol, 
               # annoCol = TRUE
               )

DoHeatmap(sce1, genes_to_check, size=3,
          group.colors = colorRampPalette(brewer.pal(12, "Paired"))(12)) +
  scale_fill_gradientn(colors = c("#DFC27D", "white", "#35978F"))
ggsave(filename = "./human_AAA_B_cells_top5_cluster.pdf", width = 8, height = 8) 
# "white","grey","#08519C"
# "#6395C7", "white", "#E06EAD"

# heatmap+enrichment
# devtools::install_github("junjunlab/ClusterGVis")
library(ClusterGVis)
library(org.Hs.eg.db)

top500 <- sample.markers %>% group_by(cluster) %>% top_n(n = 500, wt = avg_log2FC)
marker_genes <- sample.markers[rownames(sample.markers) %in% genes_to_check,]
st.data <- prepareDataFromscRNA(object = sce,
                                # diffData = top500,
                                diffData = marker_genes,
                                showAverage = TRUE)
str(st.data)
enrich_all <- enrichCluster(object = st.data,
                        OrgDb = org.Hs.eg.db,
                        type = "BP",
                        organism = "hsa",
                        pvalueCutoff = 0.5,
                        topn = 7,
                        seed = 123456)
head(enrich)

# add gene name
markGenes <- unique(top200$gene)[sample(1:length(unique(top200$gene)), 40,
                                             replace = F)]
markGenes <- unique(genes_to_check)
table(markGenes %in% top500$gene)
# line plot
visCluster(object = st.data,
           plot.type = "line")

pdf('heatmap.pdf',height = 10, width = 14, onefile =F)
visCluster(object = st.data,
           plot.type = "heatmap",
           column_names_rot = 45,
           markGenes = markGenes,
           cluster.order = c(1:7))
dev.off()

pdf('heatmap_BP.pdf',height = 10, width = 14, onefile =F)
pdf('test.pdf',height = 10, width = 14, onefile =F)
visCluster(object = st.data,
           plot.type = "both",
           column_names_rot = 45,
           show_row_dend = F,
           markGenes = markGenes,
           markGenes.side = "left",
           annoTerm.data = enrich,
           line.side = "left",
           cluster.order = c(1:7),
           go.col = rep(jjAnno::useMyCol("stallion", n=7), each=7),
           add.bar = T)
dev.off()

table(sce@meta.data$group1)
count_table <- table(sce@meta.data$celltype, sce@meta.data$group1)
count_table
write.csv(count_table, "./vsmc_cells_disease_cluster_count.csv")
# count_data <- read.csv("./vsmc_cells_disease_cluster_count.csv")
count_data <- read.csv("./vsmc_cells_disease_cluster_ratio.csv")
colnames(count_data)
colnames(count_data) <- c("X", "Thoracic aortic aneurysm", "Abdominal aortic aneurysm", 
                          "Aortic dissection", "Normal aorta")
library(reshape)
# data <- melt(count_table)
data <- melt(count_data)
colnames(data) <- c("Celltype", "patients", "value")

ggplot(dat=data, aes(patients, value, fill= Celltype,
                      stratum = Celltype, alluvium = Celltype)) +   
  geom_col(position = 'stack', width = 0.6)+  
  geom_stratum(width = 0.6, color='white')+         # 添加连接线  
  geom_alluvium(alpha = 0.4, width = 0.6, color='white', linewidth = 1,  curve_type = "linear")+  
  scale_fill_manual(values = vsmc_sub_col) +              #添加柱状堆叠图颜色  
  labs(x = "", y = "VSMC subtype ratio")+ # 添加x，y轴名
  # labs(x = "", y = "VSMC subtype number")+ # 添加x，y轴名
  theme_bw()+ 
  theme(panel.grid = element_blank(),
        axis.title=element_text(size=14,color="black"), # x,y轴名设置
        axis.text = element_text(size=14,color="black"), # x,y轴文本设置
        axis.text.x = element_text(size=14, angle = 60, vjust = 1, hjust = 1),
        panel.border = element_rect(color = "black", size = 1)) 
ggsave(filename = "./group_ratio_in_each_sub_vsmc_cell.pdf", width = 5, height = 6)

# order_levels <- c("Control", "AAA", "TAA", "AD", "Ascending aorta", "Descending aorta")
# data$patients <- factor(data$patients, levels = order_levels, ordered = TRUE)
# data <- data[order(data$patients), ]
Genus <- ggplot(data=data, aes(patients, value, fill= Celltype))+
  #如果是针对分组的柱形图，则position除了可以"identity"(不调整，组内前后重叠)、还包括“stack“（堆积，默认）；"fill"(按比例堆积)；“dodge“（分散开）
  geom_bar(stat="identity",position="stack",
           color="white", 
           width=0.6,
           size=0.25)+
  scale_fill_manual(values = vsmc_sub_col)+
# "#FB9A99", "#33A02C", "#FF7F00", "#FFFF99",
# "#FDBF6F", "#1F78B4", "#CAB2D6", "#B2DF8A",
# "#B15928", "#6A3D9A", "#E31A1C", "#A6CEE3",
  # scale_fill_manual(values=c(brewer.pal(12,"Paired")[c(1,2,3,4,5,6,7,8,9,10,11,12)]))+
  labs(x = "", y = "VSMC subtype ratio")+ # 添加x，y轴名
  # labs(x = "", y = "VSMC subtype number")+ # 添加x，y轴名
  theme_bw()+ 
  theme(panel.grid = element_blank(),
        axis.title=element_text(size=14,color="black"), # x,y轴名设置
        axis.text = element_text(size=14,color="black"), # x,y轴文本设置
        axis.text.x = element_text(size=14, angle = 60, vjust = 1, hjust = 1),
        panel.border = element_rect(color = "black", size = 1)) 
Genus
ggsave(filename = "./group_number_in_each_sub_vsmc_cell.pdf", width = 5, height = 6)


meta_data <- sce@meta.data
cell_counts <- meta_data %>%
  group_by(celltype, group1) %>%
  summarise(count = n(), .groups = 'drop')
cell_proportions <- cell_counts %>%
  group_by(celltype) %>%
  mutate(percentage = count / sum(count) * 100)

############## monocle3 ############## 
library(monocle3)
scRNA <- readRDS("./vsmc_1104.rds")
levels(Idents(scRNA))       
## 构建cds数据结构（monocle3数据对象）
data <- GetAssayData(scRNA, assay = 'RNA', layer = 'counts')
cell_metadata <- scRNA@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(scRNA))
rownames(gene_annotation) <- rownames(data)
cds <- new_cell_data_set(data,                         
                         cell_metadata = cell_metadata,                         
                         gene_metadata = gene_annotation)
cds <- preprocess_cds(cds, num_dim = 100)  # 数据标准化
plot_pc_variance_explained(cds) # 确认设定的num_dim数是否足够代表主要变异
cds <- reduce_dimension(cds, preprocess_method = "PCA") # 降维，PCA或者LSI
plot_cells(cds, reduction_method="UMAP", color_cells_by="celltype") + 
  ggtitle('cds.umap')
save(cds, file = "cds.Rdata")
load("./cds.Rdata")

##从seurat导入整合过的umap坐标
cds.embed <- cds@int_colData$reducedDims$UMAP
int.embed <- Embeddings(scRNA, reduction = "umap")
int.embed <- int.embed[rownames(cds.embed),]
cds@int_colData$reducedDims$UMAP <- int.embed
plot_cells(cds, reduction_method="UMAP", color_cells_by="celltype") + ggtitle('int.umap')

## Monocle3聚类分群
cds <- cluster_cells(cds)
p1 <- plot_cells(cds, show_trajectory_graph = FALSE) + ggtitle("label by clusterID")
p2 <- plot_cells(cds, color_cells_by = "partition", show_trajectory_graph = FALSE) +   
  ggtitle("label by partitionID")
wrap_plots(p1, p2)

## 识别轨迹
cds <- learn_graph(cds)
plot_cells(cds, label_groups_by_cluster = FALSE, label_leaves = FALSE, label_branch_points = FALSE)
plot_cells(cds, color_cells_by = "celltype", # color_cells_by可以修改           
           label_groups_by_cluster=FALSE, label_leaves=FALSE, label_branch_points=FALSE)
plot_cells(cds, color_cells_by = "celltype") # color_cells_by 设置展示分组情况
plot_cells(cds, genes=c("CCR6","CXCR3", "TP53")) # genes参数可视化基因的变化
# 用order_cells进行起点排序
cds <- order_cells(cds)
plot_cells(cds,color_cells_by = "celltype",     
           label_roots = FALSE,
           label_cell_groups=FALSE, label_leaves=FALSE, 
           label_branch_points=FALSE, graph_label_size=1.5)+
  scale_color_manual(values=vsmc_sub_col)
ggsave("./vsmc_sub_monocles_celltype.pdf", width = 4.5, height = 3.5)
  # theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
  #       axis.text.y = element_blank(),
  #       axis.ticks.y = element_blank(),
  #       axis.text.x = element_blank(),
  #       axis.ticks.x = element_blank())

plot_cells(cds, color_cells_by = "pseudotime", 
           label_cell_groups=FALSE, label_roots = FALSE,
           label_leaves=FALSE, label_branch_points=FALSE, graph_label_size=1.5)
ggsave("./vsmc_sub_monocles_pseudotime.pdf", width = 4.5, height = 3.5)

############## slingshot ############## 
library(slingshot)
library(SingleCellExperiment)
library(qs)
library(tidyverse)
library(RColorBrewer)

sce1 <- as.SingleCellExperiment(sce)
sce1 <- slingshot(data=sce1,
                 clusterLabels='celltype',
                 reducedDim='UMAP',
                 start.clus= 'VSMC1',    #可指定起点亚群
                 end.clus=NULL       #可指定终点亚群
)
colnames(colData(sce1))
# 可以通过“type”参数查看基于聚类的最小生成树最初是如何估计谱系结构的
plot(reducedDims(sce1)$UMAP, col=vsmc_sub_col[sce1$celltype], cex=0.5, pch=16, asp=1)
lines(SlingshotDataSet(sce1), lwd=2, col='black', type='lineages')
# 查看各个 lineage
pdf("./slingshot_vsmc.pdf", width = 6, height = 5)
plot(reducedDims(sce1)$UMAP, col=vsmc_sub_col[sce1$celltype], pch=16, asp=1)
lines(SlingshotDataSet(sce1), lwd=3, col=brewer.pal(8,"Dark2")) # 
legend("right", legend=paste0("lineage",1:3),
       # col=unique(brewer.pal(6,"Set1")),
       col=brewer.pal(8,"Dark2"),
       inset=0.8,
       pch=16)
dev.off()
summary(sce1$slingPseudotime_3)

pdf(file = "./slingshot_lineage2.pdf", width=6, height=5)
plot(reducedDims(sce1)$UMAP, col=vsmc_sub_col[sce1$celltype], pch=16, asp=1)
lines(SlingshotDataSet(sce1), lwd=2, col=brewer.pal(8,"Dark2"))
legend("right",
       legend=paste0("lineage",1:3),
       #col=unique(brewer.pal(6,"Set1")),
       col=brewer.pal(8,"Dark2"),
       inset=0.8,
       pch=16)
dev.off()

th <- theme(axis.text.x = element_text(angle = 60, hjust=1))
p_all_markers <- DotPlot(sce1, features = rev(g), group.by = 'celltype') +
  coord_flip() + th +
  scale_color_gradientn(colours = c("#053061", "#4393C3", "#F7F7F7", "#D6604D", "#67001F"))
ggsave(p_all_markers, filename = './degs_cd31_D7_sub_endo.pdf', width = 6, height = 20)

#### COSG: 使用COSG寻找差异基因
pro = 'cosg_celltype_'
library(COSG)
marker_cosg <- cosg(sce, groups='all', assay='RNA',
  slot='data', mu=1, n_genes_user=100)
save(marker_cosg, file = paste0(pro,'marker_cosg.Rdata'))

x_BP <- compareCluster(marker_cosg[[1]], fun='enrichGO', OrgDb = 'org.Hs.eg.db', 
                       keyType = 'SYMBOL', ont="BP")
p <- dotplot(x_BP, showCategory=5, label_format=50) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size = 20),
        axis.text.y = element_text(size=18),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = c("#276419", "#E6F5D0")) # "#330066", "#FFCC33"
p
ggsave(p, filename = './vsmc_cosg_go_top5_0422.pdf', width = 12, height = 16)

## gene名字的转换
symbols_list <- marker_cosg[[1]]
symbols_list
x <- lapply(symbols_list, function(y){
  # print(y)
  out <- bitr(y,fromType = 'SYMBOL', 
              toType = 'ENTREZID', OrgDb = org.Hs.eg.db)[, 2]
})
# 找到最长向量长度 
max_len = max(sapply(x, length))
# 用NA补齐其他向量，因为不一定能够所有的ID都能完成转换，会有缺失，如果有缺失就没法
# 将list直接转为data.frame
my_list <- lapply(x, function(x) {
  if(length(x) < max_len){
    c(x, rep(NA, max_len - length(x)))
  }else{
    x
  }
})
# 转换为数据框
gene <- as.data.frame(my_list)
colnames(gene) <- names(x)
# KEGG通路富集
x2 <- compareCluster(gene, fun ="enrichKEGG", organism ='hsa', pvalueCutoff = 0.05)
save(x2, file = "enrichKEGG.Rdata")
KEGG_plot <- dotplot(x2, showCategory=7, label_format=70) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size=20),
        axis.text.y = element_text(size=20),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = brewer.pal(11, "RdGy")) +
  # 修改横坐标去除括号后的部分
  scale_x_discrete(labels = function(x) gsub("\\(.*\\)", "", x))
  # scale_fill_gradientn(colours = c("#66C2A5","#ABDDA4","#E6F598","#F6E8C3"))
#  "#FCBBA1", "#FFF5F0" "#FEE0D2"
KEGG_plot                  
ggsave(KEGG_plot, filename = './vsmc_cosg_KEGG_top7_1203.pdf', width = 12, height = 13)

res <- x2@compareClusterResult
## 将富集结果中的 ENTREZID 重新转为 SYMBOL， geneID 转换 method2
for (i in 1:dim(res)[1]) {
  arr = unlist(strsplit(as.character(res[i,"geneID"]), split="/"))
  gene_names = paste(unique(names(Symbol[Symbol %in% arr])), collapse="/")
  res[i,"geneID"] = gene_names
}
# geneID 转换 method2
compare_results <- x2@compareClusterResult
compare_results$geneID_list <- str_split(compare_results$geneID, "/")
# 创建一个函数，将 ENTREZID 转换为 SYMBOL
convert_to_symbol <- function(entrez_ids) {
  symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db,                     # 数据库（替换为适合的物种）
    keys = entrez_ids,                # ENTREZID 列表
    column = "SYMBOL",                # 转换为 SYMBOL
    keytype = "ENTREZID",             # 输入类型是 ENTREZID
    multiVals = "first"               # 如果有多个映射结果，取第一个
  )
  return(symbols)
}

library(cols4all)
library(viridis)

vsmc_sub_col[1]
cmap <- c("viridis", "magma", "inferno", "plasma", "cividis", 
          "rocket", "mako", "turbo")

dt <- read.csv("./vsmc_KEGG_results_6.csv")
dt <- compare_results_1
mycol1 <- c("#D51F25", "#272E6A", "#1F8A42", "#89288F", "#F47D2C","#8A9FD1")
dt$ONTOLOGY <- c("KEGG")
colnames(dt)
p <- ggplot(data = dt, aes(x = Count, y = Description, fill=Cluster)) +    # fill=category 
  geom_bar(width = 0.5, stat = 'identity') +     
  theme_classic() +      
  scale_x_continuous(expand = c(0,0.5)) +
  # scale_fill_manual(values = vsmc_sub_col[2])
  scale_fill_manual(values = alpha(mycol1, 0.66))

p1 <- p + scale_x_continuous(expand = c(0,0)) +
  theme(axis.text.y = element_blank()) +      
  geom_text(data = dt,            
            aes(x = 0.1, y = Description, label = Description),            
            size = 4.8,            
            hjust = 0) 

p2 <- p1 + geom_text(data = dt,            
                     aes(x = 0.1, y = Description, label = geneSYMBOL, color=-log10(pvalue)),           
                     size = 4,            
                     fontface = 'italic',            
                     hjust = 0,            
                     vjust = 2.5) +  # #垂直偏移，调整文本向下          
  scale_colour_viridis(option=cmap[6], direction=-1)  # cmap[7]

p3 <- p2 +    
  labs(y = 'KEGG enrichment of VSMC6') +
  theme(      
    plot.title = element_text(size = 13, face = 'bold'),
    axis.title = element_text(size = 11),      
    axis.text = element_text(size = 11),      
    axis.ticks.y = element_blank()) 
p3
ggsave("vsmc4_KEGG.pdf", p3, w=8, h=8)

# Reactome 
library(org.Hs.eg.db)
library(reactome.db)
library(ReactomePA)
x3 <- compareCluster(gene, fun="enrichPathway", organism = 'human', pvalueCutoff=0.05)
reat_plot <- dotplot(x3, showCategory=5, label_format=45) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size = 20),
        axis.text.y = element_text(size=18),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = c("#8C510A", "#F6E8C3"))
reat_plot
ggsave(reat_plot, filename = './endo_cosg_Reactome_top6.pdf', width = 14, height = 16)

library(readxl)
degs <- read_excel("./DSP_SMA_DEGs.xlsx", sheet = 4)
library(homologene)
conversion_results_aaa <- homologene(degs$Gene, inTax = 10090, outTax = 9606)
# conversion_results_aaa <- conversion_results_aaa$`9606` # 748

###### CytoTRACE2
setwd("./aorta/03_Subtype/vsmc/")
sce <- readRDS("./vsmc.clean.rds")
expression_data <- GetAssayData(sce, layer ='counts')
cytotrace2_result_sce <- cytotrace2(sce, 
                                    is_seurat = TRUE,
                                    slot_type = "counts",
                                    species = 'human', #默认是小鼠，这里是人的数据所以改为human
                                    seed = 123)
cytotrace2_result_sce <- readRDS("./cytotrace2_result_sce.rds")

annotation <- data.frame(phenotype = sce@meta.data$celltype) %>%   
  set_rownames(., colnames(sce))
plots <- plotData(cytotrace2_result = cytotrace2_result_sce,                   
                  annotation = annotation,                   
                  is_seurat = TRUE)
plots$CytoTRACE2_UMAP
plots$CytoTRACE2_Potency_UMAP
plots$CytoTRACE2_Relative_UMAP
plots$Phenotype_UMAP
plots$CytoTRACE2_Boxplot_byPheno

vsmc_sub_col <- c("#D51F25", "#272E6A", "#1F8A42", "#89288F", 
                  "#F47D2C", "#FEE502", "#8A9FD1")

str(cytotrace2_result_sce@meta.data[["CytoTRACE2_Score"]])
cytotrace2_result_sce@meta.data[["CytoTRACE2_Score"]] <- as.numeric(cytotrace2_result_sce@meta.data[["CytoTRACE2_Score"]])
DimPlot(cytotrace2_result_sce, reduction = "umap",
        group.by = "CytoTRACE2_Score",
        # cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = F, repel = F, shuffle = T) + scale_color_viridis_c(option="viridis")

# 获取 CytoTRACE2 评分
cyto_scores <- colData(cytotrace2_result_sce)$CytoTRACE2_Score

# 确保细胞顺序匹配
sce <- sce[, colnames(cytotrace2_result_sce)]
colData(sce)$CytoTRACE2_Score <- cyto_scores  # 添加评分
# 设定 cytotrace2_result_sce 的降维信息与 sce 一致
reducedDims(cytotrace2_result_sce)$UMAP <- reducedDims(sce)$UMAP
library(ggplot2)

# 获取 UMAP 坐标
umap_df <- data.frame(
  UMAP1 = reducedDim(sce, "UMAP")[, 1],
  UMAP2 = reducedDim(sce, "UMAP")[, 2],
  CytoTRACE2_Score = colData(sce)$CytoTRACE2_Score
)

ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = CytoTRACE2_Score)) +
  geom_point(size = 1, alpha = 0.8) +
  scale_color_viridis_c(option = "magma") +  # 颜色渐变
  labs(title = "UMAP visualization with CytoTRACE2 Score",
       x = "UMAP1", y = "UMAP2", color = "CytoTRACE2 Score") +
  theme_minimal()
