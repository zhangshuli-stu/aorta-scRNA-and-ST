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

mycol <- colorRampPalette(brewer.pal(12, "Paired"))(ncluster)
cols <- brewer.pal(9, name = "RdPu")

library(scales)
pal <- pal_npg("nrc")(10)
show_col(pal)
#配色方案
my36colors <- c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', 
                '#476D87', '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', 
                '#8C549C', '#585658', '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', 
                '#58A4C3', '#E4C755', '#F7F398', '#AA9A59', '#E63863', '#E39A35', 
                '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B', '#712820', '#DCC1DD', 
                '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963', '#968175')

my12colors <- c("#476D87", "#D9AB42","#A35E47","#0F4C3A","#563F2E","#78C2C4",
                "#C73E3A", "#B47157","#2B5F75","#712820",'#585658','#968175')

sce <- readRDS("./sce1.subtype.rds")  

######################### Endothelials ##########################
setwd("./03_Subtype/endo/")
sce <- readRDS("./Endothelial_sce.rds")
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
p1 <- DimPlot(sce1, reduction = "umap_naive", group.by = "orig.ident", 
              label=F, cols = colorRampPalette(brewer.pal(12, "Paired"))(67)) # cols = brewer.pal(12,"Paired")[1:8]
p1_1 <- DimPlot(sce1, reduction = "umap_harmony", group.by = "orig.ident", 
                label=F, cols = colorRampPalette(brewer.pal(12, "Paired"))(67))
p1+p1_1
ggsave(p1+p1_1, filename="./Dimplot_harmony_afterQC.pdf", width=20, height = 5)

ElbowPlot(sce1, ndims = 50, reduction = "harmony") # 20看起来就行

for (i in c(15, 20, 25, 30, 35, 40)) {
  sce1 <- FindNeighbors(sce1, reduction = "harmony", dims = 1:i) %>% FindClusters(resolution = 0.2)
  sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:i)
  plot_i <- print(DimPlot(sce1, reduction = "umap", label = TRUE, pt.size = 1, repel = TRUE, label.size = 5))
  plotname <- paste("plot_", i, sep = "")
  assign(plotname, plot_i)
  print(plot_i)
}
p = plot_15 + plot_20 + plot_25 + plot_30 + plot_35 + plot_40  + plot_layout(ncol = 3)
p
ggsave(p, filename = "./dim.15-40.pdf", width = 20, height = 8)
# 选择dims=25
set.seed(123) 
sce1 <- FindNeighbors(sce1, reduction = "harmony", dims = 1:25)
sce1 <- FindClusters(sce1, resolution = seq(0.2, 0.8, 0.1))
### 多个分辨率的分群信息会保存在metadata中
clustree(sce1@meta.data, prefix = "RNA_snn_res.")
ggsave(filename = "./clustree.pdf", width = 10, height = 10)
sce1 <- FindClusters(sce1, resolution = 0.1)
p0 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.1", label = T, repel = F, shuffle = T)
p1 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.2", label = T, repel = F, shuffle = T)
p2 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.3", label = T, repel = F, shuffle = T)
p3 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.4", label = T, repel = F, shuffle = T)
p4 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.5", label = T, repel = F, shuffle = T)
p5 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.6", label = T, repel = F, shuffle = T)
p6 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.7", label = T, repel = F, shuffle = T)
p7 <- DimPlot(sce1, reduction = "umap", group.by = "RNA_snn_res.0.8", label = T, repel = F, shuffle = T)
p <-p1 + p2 + p3 + p4 + p5 + p6 + p7 + plot_layout(ncol = 4)
p
ggsave(p, filename = "./RNA_snn_res.0.2-0.8.pdf", width = 20, height = 8) 
# 分辨率选0.3,"RNA_snn_res.0.3"，删除其余的RNA_snn_res
sce1@meta.data <- sce1@meta.data[,-which(colnames(sce1@meta.data) %in% 
                                           c("RNA_snn_res.0.2", "RNA_snn_res.0.4", 
                                             "RNA_snn_res.0.5", "RNA_snn_res.0.6", 
                                             "RNA_snn_res.0.7", "RNA_snn_res.0.8"))]
# 查看特定分辨率的分群效果
colnames(sce1@meta.data)
table(sce1$RNA_snn_res.0.3)
colnames(sce1@meta.data)

# 最终降纬参数：dim=25, res=0.3
sce1 <- FindNeighbors(sce1, reduction = "harmony", dims = 1:25)
table(sce1@meta.data$seurat_clusters)
sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:25)
sce1 <- RunTSNE(sce1, reduction = "harmony", dims = 1:25)

sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:25, 
                 reduction.name = 'umap', reduction.key = 'UMAP_')

sel.clust = "RNA_snn_res.0.3"
sce1 <- SetIdent(sce1, value = sel.clust)
table(sce1@active.ident) 

length(unique(sce1[[]]$RNA_snn_res.0.3))

DimPlot(sce1, reduction = "tsne", 
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)

DimPlot(sce1, reduction = "umap", 
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)
DimPlot(sce1, reduction = "umap",  group.by = "group",
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)

sce_raw$celltype1 <- sce1@meta.data[["celltype"]]
DimPlot(sce_raw, reduction = "umap_naive", group.by = "celltype1",
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)
DimPlot(sce_raw, reduction = "umap_naive", group.by = "group",
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)

DimPlot(sce1, reduction = "umap", cols = my36colors, label = T, pt.size = 1) +
  labs(x = "UMAP_1", y = "UMAP_2",title = "Endothelials") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
ggsave(filename = "./aorta_Endo_cells_umap_1.pdf", width = 6, height = 5) 

sample.markers <- FindAllMarkers(sce1, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
saveRDS(sample.markers, "./subcelltype_markers_1.Rdata")
top10 <- sample.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
# 保存每个cluster top10的marker基因
top10_table <- unstack(top10, gene ~ cluster)
names(top10_table) <- gsub("X", "cluster", names(top10_table))
write.csv(file="./top10_marker_genes_Endothelial.csv", top10_table, row.names=F)

genes_to_check <- c(
  'PECAM1', 'VWF',  'POSTN', 'SLCO2A1', 'FLT1',  #  0,  'GPM6A', 'PRSS23','ERG',
  #  1,  'PRSS23', 'PAM',  'ADAMTS1', 'COL4A2',
  'FABP4', 'FABP5', 'PLVAP', 'AQP1', 'SPARCL1', 'HYAL2', 
  # 2, 'ADAMTS1', 'CTSH', 'THBD', 'IL33', 'CLU', 
  'CXCL12', 'MGLL', 'RBP7',  #   3, 'GPIHBP1', 'RGCC', 'ICAM2', 'CDH5',
  'ELN', 'LAMA2', 'PAM', # 4
  'LYVE1', 'PROX1', 'PARD6G', 'RELN',  'MMRN1',  #  5 'NTS', 'CD36', 'FLT4', 'MAF', 
  'FKBP5', 'EDN1', 'BMX',  # 7  'EFEMP1',  
  'ACTA2', 'VIM', 'COL1A1',   #  8,  'RBP1', 'HTRA1','TIMP1', 'COL6A1', 'BGN', 'MGP', 
  'IGFBP5', 'CFH', 'NDRG1', 'SEMA3C' #  9 , 'VCAM1','LAMA4',
  # 'THBS1'  # 10
)  

# genes_to_check <- c('ERG', 'KDR', 'TOP2A', 'COL1A1')
genes_to_check <- unique(genes_to_check)

DotPlot(sce1, features = unique(genes_to_check)) + coord_flip() + th +
  scale_color_gradientn(colours = c("#053061", "#4393C3", "#F7F7F7", "#D6604D", "#67001F"))
ggsave(filename = "./human_aorta_endo_marker_cluster_2.pdf", width = 7, height = 10) 

celltype <- data.frame(ClusterID=0:10, celltype= 0:10) 

celltype[celltype$ClusterID %in% c(0,1),2]='EC0'
celltype[celltype$ClusterID %in% c(2,10,6,3),2]='EC1'
celltype[celltype$ClusterID %in% c(4),2]='EC2'
celltype[celltype$ClusterID %in% c(5),2]='EC3'
celltype[celltype$ClusterID %in% c(7),2]='EC4' 
celltype[celltype$ClusterID %in% c(8),2]='EC5'
celltype[celltype$ClusterID %in% c(9),2]='EC6'
table(celltype$celltype)

sce1 <- SetIdent(sce1, value = "RNA_snn_res.0.3")

sce1@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  sce1@meta.data[which(sce1@meta.data$RNA_snn_res.0.3
                       == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(sce1@meta.data$celltype)

levels_order <- c("EC0", "EC1", "EC2", "EC3", 
                  "EC4", "EC5", "EC6")
sce1@meta.data[["celltype"]] <- factor(sce1@meta.data[["celltype"]], 
                                        levels = levels_order)
sce1 <- SetIdent(sce1, value = "celltype")
saveRDS(sce1, "./sce1.subtype.rds")

# th=theme(axis.text.x = element_text(angle = 60, vjust = 0.5, hjust=0.5)) 
th <- theme(axis.text.x = element_text(angle = 60, hjust=1)) 
library(patchwork)
p_all_markers <- DotPlot(sce1, features = unique(genes_to_check), group.by = 'celltype') + 
  coord_flip() + th +
  scale_color_gradientn(colours = c("#053061", "#4393C3", "#F7F7F7", "#D6604D", "#67001F"))
ggsave(p_all_markers, filename = './markers_by_subtype_new_1.pdf', width = 6, height = 7)

DimPlot(sce1, reduction = "tsne", 
        # cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = F, repel = F, shuffle = T)

DimPlot(sce1, reduction = "umap", group.by = "group1",
        cols = brewer.pal(4, "Set1"),
        # cols = colorRampPalette(brewer.pal(9, "Set1"))(5),
        label = F, repel = F, shuffle = T)
ggsave(filename = "./aorta_Endo_subtype_group.pdf", width = 7, height = 5) 

#endo_sub_col <- colorRampPalette(brewer.pal(12, "Paired"))(9)
endo_sub_col <- brewer.pal(12, "Paired")
DimPlot(sce1, reduction = "umap", cols = endo_sub_col, label = T, pt.size = 1) +
  labs(x = "UMAP_1", y = "UMAP_2",title = "Endothelials") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
ggsave(filename = "./aorta_Endo_subtype_umap.pdf", width = 4.6, height = 4) 

DimPlot(sce1, reduction = "tsne", group.by = "celltype", label = T, pt.size = 1,
        cols = colorRampPalette(brewer.pal(8, "Set2"))(10)) +
  labs(x = "tSNE_1", y = "tSNE_2",title = "B cells") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

FeaturePlot(sce1, features = c("VWF", "PECAM1", "VIM", "PGF", 
                               "CDH5", "ICAM2", "ICAM1", "TIE1", "POSTN"), 
            reduction = "umap",
            ncol = 5, label.size = 3,
            cols = brewer.pal(9, name = "RdPu")) 

library(scRNAtoolVis)
featurePlot(object = sce1,
            genes =  c("VWF", "PECAM1", "VIM", "PGF", 
                       "CDH5", "ICAM2", "ICAM1", "TIE1", "POSTN"),
            quantile.val = 1,
            nrow = 2,ncol = 5, add.corArrow = T)

gene <- c("VWF", "PECAM1", "VIM", "PGF", 
          "CDH5", "ICAM2", "ICAM1", "TIE1", "POSTN")
i=1
plots=list()
for (i in 1:length(gene)){
  plots[[i]]=FeaturePlot_scCustom(seurat_object = sce1, reduction = "umap",
                                  colors_use = colorRampPalette(c("#FFF7F3", "#F768A1", "#49006A"))(50),
                                  features = gene[i]) + NoAxes() 
}
library(patchwork)
p <- wrap_plots(plots, ncol = 5)
p

FeaturePlot(sce1, features = c('COL6A1', 'COL1A1', 'VIM', 'TIMP1', 'ACTA2', 'RBP1', 'HTRA1', 'MGP', 'BGN', 'IGFBP5'), reduction = "umap",
            ncol = 5, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))
VlnPlot(sce1, features = c('COL6A1', 'COL1A1', 'VIM', 'TIMP1', 'ACTA2', 'RBP1', 'HTRA1', 'MGP', 'BGN', 'IGFBP5'),
        pt.size=0, cols=endo_sub_col, ncol = 5) + theme(legend.position = "none") 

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

FeaturePlot(sce, features = c("F10"), reduction = "umap",
            ncol = 1, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))
VlnPlot(sce, features = c("F10"), cols = my36colors)
VlnPlot(sce, features = c("F10"), cols = my36colors, split.by = "group")
ggsave("./F10_1.pdf", width = 15, height = 6)
ggsave("./EC5_PROX1_LYVE1.pdf", width = 8.5, height = 4)

FeaturePlot(sce1, features = c("SEMA3C"), reduction = "umap",
            ncol = 1, label.size = 3,
            cols = brewer.pal(9, name = "RdPu"))
ggsave("./EC9_SEMA3C.pdf", width = 4.5, height = 4)

sample.markers <- FindAllMarkers(sce1, only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
save(sample.markers, file = "sample.markers.Rdata")
load("./sample.markers.Rdata")
top5 <- sample.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
top10 <- sample.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top10_table <- unstack(top10, gene ~ cluster)
names(top10_table) <- gsub("X", "cluster", names(top10_table))
write.csv(top10_table, file = "./top10_marker_genes.csv", row.names=F)
library(scRNAtoolVis)
jjVolcano(diffData = sample.markers,
          # log2FC.cutoff = 0.5,
          col.type = "adjustP",
          # tile.col = endo_sub_col,
          # aesCol = c("#E1BB74", "#8BB399"),
          # aesCol = c('purple','orange'),
          aesCol = c("#8BB399", "#E1BB74"),
          #aesCol = c("#676C44",  "#E7CEC7"),
          celltypeSize = 4,
          topGeneN = 5)  #+ ylim(-5,8)
ggsave(filename = "./volcano_sub_celltype_top5gene.pdf", width = 8.5, height = 8)

library(ggsci)
mycol <- pal_npg()(10)
averageHeatmap(object = sce1, markerGene = genes_to_check,
               htCol = c("#DFC27D", "white", "#35978F"),
               annoCol = TRUE, myanCol = mycol)

DoHeatmap(sce1, genes_to_check, size=3,
          group.colors = colorRampPalette(brewer.pal(12, "Paired"))(12)) +
  scale_fill_gradientn(colors = c("#DFC27D", "white", "#35978F"))
ggsave(filename = "./human_AAA_B_cells_top5_cluster.pdf", width = 8, height = 8) 
# "white","grey","#08519C"
# "#6395C7", "white", "#E06EAD"

table(sce1@meta.data$group)
sce1@meta.data$group[sce1@meta.data$group == "ascending aorta"] <- "Ascending aorta"
sce1@meta.data$group[sce1@meta.data$group == "descending aorta"] <- "Descending aorta"

count_table <- table(sce1@meta.data$celltype, sce1@meta.data$group1)
count_table
write.csv(count_table, "./endo_cells_disease_count.csv")
count_data <- read.csv("./endo_cells_disease_count.csv")
count_data <- count_data[, 1:5]
# colnames(count_data) <- c("X", "AAA", "AD", "Ascending aorta", "Control", "Descending aorta", "TAA")
colnames(count_data) <- c("X", "Thoracic aortic aneurysm", "Abdominal aortic aneurysm", 
                          "Aortic dissection", "Normal aorta")

library(reshape)
# data <- melt(count_table)
data <- melt(count_data)
colnames(data) <- c("Celltype", "patients", "value")
# order_levels <- c("Control", "AAA", "TAA", "AD", "Ascending aorta", "Descending aorta")
# data$patients <- factor(data$patients, levels = order_levels, ordered = TRUE)
# data <- data[order(data$patients), ]
Genus <- ggplot(data=data, aes(patients, value, fill= Celltype))+
  #如果是针对分组的柱形图，则position除了可以"identity"(不调整，组内前后重叠)、还包括“stack“（堆积，默认）；"fill"(按比例堆积)；“dodge“（分散开）
  geom_bar(stat="identity",position="stack",
           color="white", 
           width=0.6,
           size=0.25)+
  scale_fill_manual(values = endo_sub_col)+
# "#FB9A99", "#33A02C", "#FF7F00", "#FFFF99",
# "#FDBF6F", "#1F78B4", "#CAB2D6", "#B2DF8A",
# "#B15928", "#6A3D9A", "#E31A1C", "#A6CEE3",
  # scale_fill_manual(values=c(brewer.pal(12,"Paired")[c(1,2,3,4,5,6,7,8,9,10,11,12)]))+
  labs(x = "", y = "Endo subtype ratio")+ # 添加x，y轴名
  #labs(x = "", y = "Cell number")+ # 添加x，y轴名
  theme_bw()+ 
  theme(panel.grid = element_blank(),
        axis.title=element_text(size=14,color="black"), # x,y轴名设置
        axis.text = element_text(size=14,color="black"), # x,y轴文本设置
        axis.text.x = element_text(size=14, angle = 60, vjust = 1, hjust = 1),
        panel.border = element_rect(color = "black", size = 1)) 
Genus
# ggsave(filename = "./group_number_in_each_sub_endo_cell.pdf", width = 6, height = 6)
ggsave(filename = "./group_ratio_in_each_sub_endo_cell.pdf", width = 4.5, height = 6)

library(ggplot2)
library(cols4all)
library(viridis)
# 将GO terms description转换为因子，指定绘图顺序：
dt <- go_enrich_results_result
dt <- read.csv("./GO_enrichresults.csv")

mycol3 <- c("#1F77B4", "#FF7F0E", "#2CA02C")
cmap <- c("viridis", "magma", "inferno", "plasma", "cividis", 
          "rocket", "mako", "turbo")

colnames(dt)
dt$Description <- factor(dt$Description, levels = rev(dt$Description))
# 基础富集条形图绘制：
p <- ggplot(data = dt, aes(x = Count, y = Description, fill=ONTOLOGY)) +     
  geom_bar(width = 0.5, stat = 'identity') +     
  theme_classic() +      
  scale_x_continuous(expand = c(0,0.5)) +     
  scale_fill_manual(values = alpha(mycol3, 0.66))

p1 <- p + scale_x_continuous(expand = c(0,0)) +
  theme(axis.text.y = element_blank()) +      
  geom_text(data = dt,            
            aes(x = 0.1, y = Description, label = Description),            
            size = 4.8,            
            hjust = 0) 
p2 <- p1 + geom_text(data = dt,            
                   aes(x = 0.1, y = Description, label = geneID, color=-log10(pvalue)),           
                   size = 4,            
                   fontface = 'italic',            
                   hjust = 0,            
                   vjust = 2.2) +  # #垂直偏移，调整文本向下          
  scale_colour_viridis(option=cmap[7], direction=-1)  # cmap[7]
p2
p3 <- p2 +    
  labs(y = 'GO term') +
  theme(      
    plot.title = element_text(size = 13, face = 'bold'),
    axis.title = element_text(size = 11),      
    axis.text = element_text(size = 11),      
    axis.ticks.y = element_blank()) 
p3
ggsave("gene_GO_DAPAvsAAA.pdf", p3, w=8.5, h=7)

#### KEGG富集 ####
gene_entrez <- bitr(g, #数据集
                       fromType="SYMBOL", #输入格式
                       toType="ENTREZID", # 转为ENTERZID格式
                       OrgDb="org.Hs.eg.db")
kegg_enrich_results <- enrichKEGG(gene  = gene_entrez$ENTREZID,
                                     organism  = "hsa", #物种人类 hsa 小鼠mmu
                                     pvalueCutoff = 0.05,
                                     qvalueCutoff = 0.2)
ekegg_SYMBOL <- DOSE::setReadable(kegg_enrich_results,
                                  OrgDb = "org.Hs.eg.db",
                                  keyType = "ENTREZID")
kegg_enrich_results_result <- data.frame(ekegg_SYMBOL@result)
write.csv(kegg_enrich_results_result, './KEGG_enrichresults_DAPAvsAAA.csv')

dt <- read.csv("./KEGG_enrichresults_DAPAvsAAA.csv")
dt <- kegg_enrich_results_result
dt <- dt[dt$pvalue <= 0.06,]
dt$geneID <- sapply(dt$geneID, function(x) gsub("/", ", ", x))
dt$ONTOLOGY <- c("KEGG")
colnames(dt)
p <- ggplot(data = dt, aes(x = Count, y = Description, fill=ONTOLOGY)) +    # fill=category 
  geom_bar(width = 0.5, stat = 'identity') +     
  theme_classic() +      
  scale_x_continuous(expand = c(0,0.5))     
  # scale_fill_manual(values = alpha(mycol2, 0.66))

p1 <- p + scale_x_continuous(expand = c(0,0)) +
  theme(axis.text.y = element_blank()) +      
  geom_text(data = dt,            
            aes(x = 0.1, y = Description, label = Description),            
            size = 4.8,            
            hjust = 0) 

p2 <- p1 + geom_text(data = dt,            
                     aes(x = 0.1, y = Description, label = geneID, color=-log10(pvalue)),           
                     size = 4,            
                     fontface = 'italic',            
                     hjust = 0,            
                     vjust = 2.32) +  # #垂直偏移，调整文本向下          
  scale_colour_viridis(option=cmap[6], direction=-1)  # cmap[7]

p3 <- p2 +    
  labs(y = 'KEGG term') +
  theme(      
    plot.title = element_text(size = 13, face = 'bold'),
    axis.title = element_text(size = 11),      
    axis.text = element_text(size = 11),      
    axis.ticks.y = element_blank()) 
p3
ggsave("gene_KEGG_DAPAvsAAA.pdf", p3, w=9, h=5)

#### COSG: 使用COSG寻找差异基因
pro = 'cosg_celltype_'
library(COSG)
marker_cosg <- cosg(sce1, groups='all', assay='RNA',
  slot='data', mu=1, n_genes_user=100)
save(marker_cosg, file = paste0(pro,'marker_cosg.Rdata'))

### 
### GO: ALL 
x_ALL <- compareCluster(marker_cosg[[1]], fun='enrichGO', OrgDb = 'org.Hs.eg.db', 
                       keyType = 'SYMBOL', ont="ALL", pvalueCutoff = 0.05)
save(x_ALL, file = "enrichGO.Rdata")
p <- dotplot(x_ALL, showCategory=5, label_format=50) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size = 20),
        axis.text.y = element_text(size=18),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = c("#980043","#E7E1EF")) 
# "#330066", "#FFCC33","#980043","#C994C7","#E7E1EF"
p
ggsave(p, filename = './Endo_cosg_go_all_top5.pdf', width = 12, height = 17)

df <- data.frame(x_ALL@compareClusterResult)
split_df <- split(df, df$Cluster)

df <- read.csv("./data1.csv")
df$Group <- 'Aorta'
colnames(df)[1] <- "CellType"
colnames(df)[2] <- "EnrichedCategory"
df <- df %>%
  mutate(ColID = paste(Group, CellType, sep = "-"))
df <- df %>%
  mutate(RowID = paste(EnrichedCategory, Description, sep = "||"))
write.csv(df,file = "./data_t.csv", row.names = F)

# BP 
x_BP = compareCluster(marker_cosg[[1]], fun='enrichGO', OrgDb = 'org.Hs.eg.db', keyType = 'SYMBOL', ont="BP")
p <- dotplot(x_BP, showCategory=5, label_format=50) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size = 20),
        axis.text.y = element_text(size=18),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = c("#276419", "#E6F5D0")) # "#330066", "#FFCC33"
p
ggsave(p, filename = './B_cosg_go_top5.pdf', width = 12, height = 16)

# MF
x_MF = compareCluster(marker_cosg[[1]], fun='enrichGO', OrgDb = 'org.Hs.eg.db', keyType = 'SYMBOL', ont="MF")
MF_P <- dotplot(x_MF, showCategory=5, label_format=50) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size = 20),
        axis.text.y = element_text(size=18),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = c("#08306B","#C6DBEF"))
MF_P
ggsave(MF_P, filename = './B_cosg_GO_MF_top5.pdf', width = 12, height = 16)

# CC
x_CC = compareCluster(marker_cosg[[1]], fun='enrichGO', 
                      OrgDb = 'org.Hs.eg.db', keyType = 'SYMBOL', ont="CC")
CC_P <- dotplot(x_CC, showCategory=5, label_format=50) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size = 20),
        axis.text.y = element_text(size=18),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = c("#49006A", "#FCC5C0"))
# pp2 <- GO_dot("CC") + scale_color_distiller(palette = "YlGnBu",direction = 1)
CC_P
ggsave(CC_P, filename = './B_cosg_GO_CC_top5.pdf', width = 12, height = 14)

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
KEGG_plot <- dotplot(x2, showCategory=5, label_format=45) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size = 22),
        axis.text.y = element_text(size=20),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = c("#66C2A5","#ABDDA4","#E6F598","#F6E8C3"))
#  "#FCBBA1", "#FFF5F0" "#FEE0D2"
KEGG_plot                  
ggsave(KEGG_plot, filename = './endo_cosg_KEGG_top5.pdf', width = 13, height = 14)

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

##### scGSVA #####
library(GSVA)
library(devtools)
library(scGSVA)

exp  <-  AverageExpression(sce)[[1]]
exp <- as.matrix(exp)
exp <- exp[rowSums(exp)>0,] 
exp[1:4,1:4]
h_df <- read.gmt("/home/data/t080553/ref/human_GSEA_gmt/h.all.v2023.1.Hs.symbols.gmt")[,c(2,1)]
h_list <- unstack(h_df)
ssgseaPar <- ssgseaParam(exp, h_list)
ssgseaScores <- gsva(ssgseaPar)
write.csv(as.data.frame(ssgseaScores), "./gsva.score.csv")
gsva_score <- read.csv("./gsva.score.plot.csv", row.names = 1)

gsva_matrix <- read.csv("./gsva.score.plot.csv")
rownames(gsva_matrix) <- gsva_matrix$X
# 假设gsva_matrix是一个富集得分矩阵
# 对每个cluster进行标准化
normalize_gsva <- function(gsva_matrix) {
  apply(gsva_matrix, 2, scale)
}
gsva_matrix <- gsva_matrix[,-1]
gsva_matrix_normalized <- normalize_gsva(gsva_matrix)
rownames(gsva_matrix_normalized) <- rownames(gsva_matrix) 
# 计算p值（可以根据每个geneset的富集得分与背景进行比较）
p_values <- apply(gsva_matrix_normalized, 1, function(x) t.test(x)$p.value)
# 计算FDR
fdr_values <- p.adjust(p_values, method = "BH")

# 将数据转换为数据框，包含geneset，cluster，NES，FDR信息
df <- data.frame(
  geneset = rep(rownames(gsva_matrix_normalized), ncol(gsva_matrix_normalized)),
  cluster = rep(colnames(gsva_matrix_normalized), each = nrow(gsva_matrix_normalized)),
  NES = as.vector(gsva_matrix_normalized),
  FDR = rep(fdr_values, ncol(gsva_matrix_normalized))
)
df$log10_FDR <- -log10(df$FDR)
df$type <- gsva_score$type
# spectral_colors <- rev(brewer.pal(11, name = "Spectral"))
df$geneset <- factor(df$geneset, levels = unique(df$geneset[order(df$type)]))
write.csv(df, "gsva_plot_df.csv")
ggplot(df, aes(y = cluster, x = geneset, color = NES, size = log10_FDR)) +
  geom_point() +
  theme_bw() +
  labs(x = " ", y = " ", color = "NES", size = "-log10(FDR)") +
  scale_color_gradient2(low = '#6699CC', mid = "#F7F7F7", high = '#CC3333') +
  # scale_color_gradient2(low = '#3288BD', mid = 'white', high = '#9E0142') +  # NES的颜色渐变
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 70, hjust=1),
        #axis.text.x = element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 12),
        panel.border = element_rect(fill=NA, color="black", size=1, linetype="solid")) +
  geom_vline(xintercept=c(8.5, 16.5,22.5), size=0.6, linetype='dashed')
  # geom_hline(yintercept=c(8.5, 16.5,22.5), size=0.6, linetype='dashed')
  # theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # 横坐标标签旋转
  # theme(legend.position = "right")
ggsave("./GSVA_EC0_6.pdf", width = 11, height = 5.5)

sample.markers
table(sample.markers$cluster)
top100 <- sample.markers %>% group_by(cluster) %>% top_n(n = 100, wt = avg_log2FC)
top100 <- data.frame(top100)
table(top100$cluster)

m_t2g <- msigdbr(species = "Homo sapiens", category = "C7") %>% 
  dplyr::select(gs_name, entrez_gene)
head(m_t2g)

vascular <- read.gmt("/home/data/t080553/ref/human_GSEA_gmt/vascular_genesets.v2024.1.Hs.gmt")[,c(2,1)]
angiogenesis <- read.gmt("/home/data/t080553/ref/human_GSEA_gmt/angiogenesis_genesets.v2024.1.Hs.gmt")[,c(2,1)]
# endothelial <- read.gmt("/home/data/t080553/ref/human_GSEA_gmt/endothelial_genesets.v2024.1.Hs.gmt")[,c(2,1)]
combined1 <- bind_rows(vascular, angiogenesis)
combine <- bind_rows(combined1, endothelial)
vascular_related_gene_set <-  combine[, c(2, 1)]
write.csv(vascular_related_gene_set, "./vascular_related_gene_set.csv")
combine_list <- unstack(combine)
# combine_list <- unstack(combined1)

exp <- AverageExpression(sce1)[[1]]
exp <- as.matrix(exp)
# h_df <- read.gmt("/home/data/t080553/ref/human_GSEA_gmt/h.all.v2023.1.Hs.symbols.gmt")[,c(2,1)]
# h_list <- unstack(h_df)
library(GSVA)
ES <- gsva(gsvaParam(exp, combine_list))
ES <- data.frame(ES)

get_top_rows <- function(column, top_n = 7) {
  top_indices <- order(column, decreasing = TRUE)[1:top_n]
  return(top_indices)
}
all_rows <- c()
for (col_name in colnames(ES)) {
  indices <- get_top_rows(ES[[col_name]])
  all_rows <- unique(c(all_rows, indices))
}

ES_top7 <- ES[all_rows, ]
ES_top5


################## pyscenic visualization ##################
library(SCopeLoomR)
library(SCENIC)
library(KernSmooth)
library(plotly)
library(BiocParallel)
library(ComplexHeatmap)
library(data.table)
library(scRNAseq)
library(grid)
library(patchwork)
library(ggplot2) 
library(stringr)

#### 1.提取 out_SCENIC.loom 信息
loom <- open_loom('out_SCENIC.loom') 
regulons_incidMat <- get_regulons(loom, column.attr.name="Regulons")
regulons_incidMat[1:4,1:4] 
regulons <- regulonsToGeneLists(regulons_incidMat)
regulonAUC <- get_regulons_AUC(loom,column.attr.name='RegulonsAUC')
regulonAucThresholds <- get_regulon_thresholds(loom)
tail(regulonAucThresholds[order(as.numeric(names(regulonAucThresholds)))])
embeddings <- get_embeddings(loom)  
close_loom(loom)
rownames(regulonAUC)
names(regulons)

#### 2.加载SeuratData
# library(SeuratData) #加载seurat数据集  
sce <- readRDS("sce1.subtype.rds")  
seurat.data <- sce
Idents(seurat.data) <- sce$celltype1
DimPlot(seurat.data, reduction = "umap", label=T ) 
sub_regulonAUC <- regulonAUC[,match(colnames(sce),colnames(regulonAUC))]
dim(sub_regulonAUC)
sce 
#确认是否一致
identical(colnames(sub_regulonAUC), colnames(sce))

cellClusters <- data.frame(row.names = colnames(sce), 
                           seurat_clusters = as.character(sce$seurat_clusters))
cellTypes <- data.frame(row.names = colnames(sce), 
                        celltype = sce$celltype)
head(cellTypes)
head(cellClusters)
sub_regulonAUC[1:4,1:4] 

save(sub_regulonAUC, cellTypes, cellClusters, sce, file = 'for_rss_and_visual.Rdata')

regulonsToPlot = c('JUN(+)', 'ETS1(+)', 'CEBPB(+)')
regulonsToPlot %in% row.names(sub_regulonAUC)
seurat.data@meta.data <- cbind(seurat.data@meta.data ,t(assay(sub_regulonAUC[regulonsToPlot,])))

# Vis
p1 = DotPlot(seurat.data, features = unique(regulonsToPlot)) + RotatedAxis()
p2 = RidgePlot(seurat.data, features = regulonsToPlot , ncol = 2) 
p3 = VlnPlot(seurat.data, features = regulonsToPlot,pt.size = 0)
p4 = FeaturePlot(seurat.data, features = regulonsToPlot, reduction = "umap")
wrap_plots(p1,p2,p3,p4)

### 4.1. TF活性均值
# 看看不同单细胞亚群的转录因子活性平均值
# Split the cells by cluster:
selectedResolution <- "celltype" # select resolution
cellsPerGroup <- split(rownames(cellTypes), 
                       cellTypes[,selectedResolution])

# 去除extened regulons，为了只保留经过 motif 分析验证过的直接调控基因，确保只分析转录因子的核心调控网络，提高调控网络的准确性
sub_regulonAUC <- sub_regulonAUC[onlyNonDuplicatedExtended(rownames(sub_regulonAUC)),] 
dim(sub_regulonAUC)

# Calculate average expression:
regulonActivity_byGroup <- sapply(cellsPerGroup, function(cells) 
                                    rowMeans(getAUC(sub_regulonAUC)[,cells]))

# Scale expression. 
# Scale函数是对 列 进行归一化，所以要把regulonActivity_byGroup转置成细胞为行，基因为列
regulonActivity_byGroup_Scaled <- t(scale(t(regulonActivity_byGroup),
                                          center = T, scale=T)) 
# 同一个regulon在不同cluster的scale处理
dim(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled <- na.omit(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled$tf <- rownames(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled$tf <- gsub("\\(\\+\\)", "", regulonActivity_byGroup_Scaled$tf)
write.csv(regulonActivity_byGroup_Scaled, "./regulonActivity_byGroup.csv")
regulonActivity_byGroup_Scaled <- read.csv("./regulonActivity_byGroup.csv", row.names = 1)
regulonActivity_byGroup_Scaled <- regulonActivity_byGroup_Scaled[,1:7]
regulonActivity_byGroup_Scaled <- t(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled <- as.data.frame(regulonActivity_byGroup_Scaled)
class(regulonActivity_byGroup_Scaled)
top_regulons <- c()
for (cell_type in colnames(regulonActivity_byGroup_Scaled)) {
  top7 <- rownames(regulonActivity_byGroup_Scaled)[
    order(regulonActivity_byGroup_Scaled[[cell_type]], decreasing = TRUE)[1:5]
  ]
  top_regulons <- unique(c(top_regulons, top7))
}
top_regulon_activity <- regulonActivity_byGroup_Scaled[top_regulons, ]

pheatmap(top_regulon_activity, 
         cluster_rows = TRUE,   # 行聚类
         cluster_cols = TRUE,   # 列聚类
         scale = "row",         # 行归一化
         main = "Top 5 Regulons in Each Cell Type",
         show_rownames = TRUE,  # 显示行名
         show_colnames = TRUE)

top_regulon_activity <- t(top_regulon_activity)
library(ComplexHeatmap)
pdf("./top5_regulon_activity.pdf", width = 8, height = )
Heatmap(
  top_regulon_activity,
  name                         = "z-score",
  # col                          = colorRamp2(seq(from=-2,to=2,length=11),rev(brewer.pal(11, "Spectral"))),
  col                          = rev(brewer.pal(11, "Spectral")),
  show_row_names               = TRUE,
  show_column_names            = TRUE,
  row_names_gp                 = gpar(fontsize = 11),
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  row_title_rot                = 0,
  cluster_rows                 = TRUE,
  cluster_row_slices           = TRUE,
  cluster_columns              = FALSE)
dev.off()

# 热图查看TF分布
Heatmap(
  regulonActivity_byGroup_Scaled,
  name                         = "z-score",
  # col                          = colorRamp2(seq(from=-2,to=2,length=11),rev(brewer.pal(11, "Spectral"))),
  col                          = rev(brewer.pal(11, "Spectral")),
  show_row_names               = TRUE,
  show_column_names            = TRUE,
  row_names_gp                 = gpar(fontsize = 6),
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  row_title_rot                = 0,
  cluster_rows                 = TRUE,
  cluster_row_slices           = TRUE,
  cluster_columns              = FALSE)

# rss查看特异TF
### 4.2. rss查看特异TF
rss <- calcRSS(AUC=getAUC(sub_regulonAUC), 
               cellAnnotation=cellTypes[colnames(sub_regulonAUC), selectedResolution]) 
rss <- na.omit(rss) 
rssPlot <- plotRSS(rss,
                   zThreshold = 3,
                   cluster_columns = FALSE,
                   order_rows = TRUE,
                   thr=0.1,
                   varName = "cellType",
                   col.low = '#330066',
                   col.mid = '#66CC66',
                   col.high = '#FFCC33'
)
plotly::ggplotly(rssPlot$plot)

# 2.rank图
cowplot::plot_grid(plotRSS_oneSet(rss,
                                  setName = table(seurat.data@active.ident)[7]%>%names(),n=5),
                   NULL,NULL,nrow = 2,byrow = T)

## Regulon Rank Plot
rssMat <- rss
PlotRegulonRank <- function(rssMat, cell.type, topn=5) {
  data <- data.frame(
    Regulons = 1:nrow(rssMat),
    RSS = sort(rssMat[, cell.type], decreasing = T),
    label = sub("(+)", "", names(sort(rssMat[, cell.type], decreasing = T)), fixed = T)
  )
  
  data$pt.col <- ifelse(data$Regulons <= topn, "#007D9B", "#BECEE3")
  data <- head(data, n=200)
  data.label <- head(data, n=topn)
  
  ggplot(data, aes(Regulons, RSS)) + 
    geom_point(size=3, color=data$pt.col) + 
    ggrepel::geom_text_repel(inherit.aes = FALSE, data = data.label, aes(Regulons, RSS, label=label), size=4) + 
    ggtitle(cell.type) + ylab("Specificity score") + 
    theme_bw(base_size = 12) + 
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line = element_line(color="black"),
          axis.ticks = element_line(color="black"),
          axis.text = element_text(color = "black"),
          plot.title = element_text(hjust = .5)
    )
}
PlotRegulonRank(rssMat, "macro1",topn = 5)
ggsave("./macro1_top5.pdf", width = 4.5, height = 5)

# 其他查看TF方式 
rss=regulonActivity_byGroup_Scaled
head(rss)
df = do.call(rbind,
             lapply(1:ncol(rss), function(i){
               dat= data.frame(
                 path  = rownames(rss),
                 cluster =   colnames(rss)[i],
                 sd.1 = rss[,i],
                 sd.2 = apply(rss[,-i], 1, median)  
               )
             }))
df$fc = df$sd.1 - df$sd.2
top5 <- df %>% group_by(cluster) %>% top_n(5, fc)
rowcn = data.frame(path = top5$cluster) 
n = rss[top5$path,] 
#rownames(rowcn) = rownames(n)
pheatmap(n,
         annotation_row = rowcn,
         show_rownames = T)

# combine TRRUST
# 加载 TRRUST 数据
trrust_data <- read.delim("./trrust_rawdata.human.tsv", header = FALSE, sep = "\t")
colnames(trrust_data) <- c("TF", "Target", "Regulation", "PMID")
tf_data <- read.csv("./regulonActivity_byGroup.csv")
# 列出需要研究的转录因子
tf_list <- tf_data$tf 
# 提取这些转录因子的靶基因
target_genes <- trrust_data %>% filter(TF %in% tf_list)
# 获取靶基因列表
target_gene_list <- unique(target_genes$Target)
target_expression <- FetchData(seurat.data, vars = target_gene_list)
seurat_obj <- sce
seurat_obj <- AddModuleScore(seurat.data, features = list(target_gene_list), name = "TF_network")

# 提取 EC1 和 EC2 群体
EC1_cells <- WhichCells(seurat.data, ident = "EC1")
EC2_cells <- WhichCells(seurat.data, ident = "EC2")
# 提取 EC1 和 EC2 中转录因子网络特征分数
EC1_network_score <- FetchData(seurat_obj, vars = "TF_network1", cells = EC1_cells)
EC2_network_score <- FetchData(seurat_obj, vars = "TF_network1", cells = EC2_cells)
df1 <- EC1_network_score
df2 <- EC2_network_score
nrow_diff <- nrow(df2) - nrow(df1)
if (nrow_diff > 0) {
  df1 <- rbind(df1, data.frame(A = rep(NA, nrow_diff), B = rep(NA, nrow_diff)))
} else if (nrow_diff < 0) {
  df2 <- rbind(df2, data.frame(C = rep(NA, -nrow_diff), D = rep(NA, -nrow_diff)))
}

combined_data <- cbind(EC1_network_score, EC2_network_score)
# 使用 Mann-Whitney U 检验比较两群体的网络特征差异
wilcox.test(as.numeric(EC1_network_score$TF_network1), 
            as.numeric(EC2_network_score$TF_network1))

# 安装并加载 ggsignif 包
library(ggsignif)

combined_data <- data.frame(
  group = rep(c("EC1", "EC2"), each = length(EC1_network_score)),
  score = c(EC1_network_score, EC2_network_score)
)

# 使用箱线图并添加显著性标记
ggplot(combined_data, aes(x = group, y = score, fill = group)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, size = 0.5, alpha = 0.5) +
  geom_signif(comparisons = list(c("EC1", "EC2")), 
              map_signif_level = TRUE) +
  theme_minimal() +
  ggtitle("TF Network Score Comparison with P-value") +
  xlab("Group") +
  ylab("TF Network Score") +
  theme(legend.position = "none")

############################# Cibersort ##########################
sce <- readRDS("./sce1.subtype.rds")

# 计算每个细胞亚群的平均表达
avg_exp_matrix <- AverageExpression(sce, return.seurat = FALSE)$RNA  # 只取 RNA 层的表达数据
avg_exp_matrix[1:5,1:5]
# 转换为 CIBERSORT 可读格式
write.table(avg_exp_matrix, file = "CIBERSORT_input.txt", sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE)

setwd("./immune_cibersort/")
source("Cibersort.R")
res_cibersort <- CIBERSORT("LM22.txt", "CIBERSORT_input.txt", perm = 1000, QN = F)
write.table(res_cibersort, file = "CIBERSORT_output.txt", sep = "\t", quote = FALSE)

immune_data <- as.data.frame(res_cibersort[, 1:22])  # 仅保留免疫细胞的 CIBERSORT 评分（第 1 至 22 列）
immune_data <- t(immune_data)
avg_exp_matrix <- as.data.frame(avg_exp_matrix)
avg_exp_matrix <- as.data.frame(t(avg_exp_matrix))
avg_exp_matrix_top1 <- as.data.frame(avg_exp_matrix[rownames(avg_exp_matrix) %in% top1$gene,])
avg_exp_matrix_top1 <- as.data.frame(t(avg_exp_matrix_top1))
cor_matrix1 <- cor(avg_exp_matrix_top1, immune_data, method = "spearman")
cor_matrix1 <- as.data.frame(cor_matrix1)
write.csv(cor_matrix1, "./cor_matrix1.csv")
write.csv(immune_data, "./immune_data.csv")
library(viridis)
cor_matrix1$cluster <- rownames(cor_matrix1)
cor_matrix1_melt <- melt(cor_matrix1)
immune_data_melt <- melt(immune_data)
# 合并相关系数和FDR数据
combined_data <- data.frame(
  EC = cor_matrix1_melt$cluster,
  ImmuneCell = cor_matrix1_melt$variable,
  Spearman = cor_matrix1_melt$value,
  FDR = immune_data_melt$value
)
combined_data <- na.omit(combined_data)
combined_data$FDR_symbol <- ifelse(combined_data$FDR < 0.001, "***",
                                   ifelse(combined_data$FDR < 0.01, "**",
                                          ifelse(combined_data$FDR < 0.05, "*", "")))

# 绘制热图
ggplot(combined_data, aes(x = ImmuneCell, y = EC, fill = Spearman)) +
  geom_tile() +
  geom_text(aes(label = FDR_symbol), color = "white", size = 5) +
  scale_fill_viridis(name = "Spearman", option = "C") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust=1),
        axis.text = element_text(color = 'black', size = 12),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        panel.border = element_rect(fill=NA, color="black", size=1, linetype="solid")) 
ggsave("./Spearman_Correlation_with_FDR_Annotations.pdf", width = 8, height = 4.5)

###### PROGENy: Pathway RespOnsive GENes for activity inference
setwd("../PROGENy_test/")
library(progeny)
model <- progeny::model_human_full
head(model)

sce <- readRDS("../sce1.subtype.rds")
expr <- GetAssayData(sce, slot = "scale.data")
# 运行 PROGENy 分析
pathway_activity <- progeny(expr, scale = TRUE, organism = "Human")
pathway_activity <- as.data.frame(pathway_activity)
pathway_activity[1:5,1:5]
celltype_info <- sce$celltype
table(rownames(pathway_activity) == names(celltype_info))

pathway_activity$celltype <- celltype_info[rownames(pathway_activity)]
# 按细胞类型汇总每个通路的得分（可以使用 mean、median 等聚合方式）
pathway_activity_summary <- aggregate(. ~ celltype, data = pathway_activity, FUN = mean)
write.csv(pathway_activity_summary, "./pathway_activity_summary.csv")
pathway_activity_long <- melt(pathway_activity_summary)
colnames(pathway_activity_long) <- c("CellType", "Pathway", "value")
ggplot(pathway_activity_long, aes(x = Pathway, y = CellType, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0, na.value = "grey") +
  # theme_bw() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust=0.8),
        axis.text = element_text(color = 'black', size = 12),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        plot.title = element_text(hjust = 0.5)
        #panel.border = element_rect(fill=NA, color="black", size=1, linetype="solid")
        ) +
  labs(title = "PROGENy") 
ggsave("./PROGENy_scores.pdf", width = 5.5, height = 3)