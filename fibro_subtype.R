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
cols = brewer.pal(9, name = "RdPu")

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


fibro_sub_col <- c("#E64B35FF", "#4DBBD5FF", "#00A087FF", "#3C5488FF",
                   "#F39B7FFF", "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#7E6148FF")

######################### fibro ##########################
setwd("./03_Subtype/fibro")
sce <- readRDS("./Fibroblast_sce.rds")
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
p <- plot_15 + plot_20 + plot_25 + plot_30 + plot_35 + plot_40  + plot_layout(ncol = 3)
ggsave(p, filename = "./dim.15-40.pdf", width = 15, height = 8)
# 选择dims=20
set.seed(123) 
sce1 <- FindNeighbors(sce1, reduction = "harmony", dims = 1:20)
sce1 <- FindClusters(sce1, resolution = seq(0.1, 0.8, 0.1))
### 多个分辨率的分群信息会保存在metadata中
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
p <-p1 + p2 + p3 + p4 + p5 + p6 + p7 + plot_layout(ncol = 4)
p
ggsave(p, filename = "./RNA_snn_res.0.1-0.8.pdf", width = 20, height = 8) # 分辨率选0.3,"RNA_snn_res.0.3"，删除其余的RNA_snn_res
sce1@meta.data <- sce1@meta.data[,-which(colnames(sce1@meta.data) %in% 
                                           c("RNA_snn_res.0.3", "RNA_snn_res.0.4", 
                                             "RNA_snn_res.0.5", "RNA_snn_res.0.6", 
                                             "RNA_snn_res.0.7", "RNA_snn_res.0.8",
                                             "RNA_snn_res.0.1", "RNA_snn_res.0.2"))]
# 查看特定分辨率的分群效果
sce1 <- FindClusters(sce1, resolution = 0.5)
colnames(sce1@meta.data)
table(sce1$RNA_snn_res.0.5)
colnames(sce1@meta.data)

# 最终降纬参数：dim=20, res=0.5
sce1 <- FindNeighbors(sce1, reduction = "harmony", dims = 1:20)
table(sce1@meta.data$seurat_clusters)
sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:20)
sce1 <- RunTSNE(sce1, reduction = "harmony", dims = 1:20)
sce1 <- RunUMAP(sce1, reduction = "harmony", dims = 1:20, 
                 reduction.name = 'umap', reduction.key = 'UMAP_')

sel.clust = "RNA_snn_res.0.5"
sce1 <- SetIdent(sce1, value = sel.clust)
table(sce1@active.ident) 
saveRDS(sce1, "sce_fibro_dimen.rds")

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
mpK <- as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)])) # 0.25

homotypic.prop <- modelHomotypic(sce1@meta.data$seurat_clusters) #可使用注释好的细胞类型
Doubletrate <- 0.075
nExp_poi <- round(Doubletrate*ncol(sce1)) # 4011
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop)) # 3509
dim.usage = 20
data <- doubletFinder(sce1, PCs = 1:dim.usage, pN = 0.25, pK = 0.12,
                      nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
colnames(data@meta.data)[ncol(data@meta.data)] = "doublet_low"
DimPlot(data, group.by="DF.classifications_0.25_0.12_4011", reduction = "umap",
        cols=c("red","#1bb3b6"), pt.size=0.8) + ggtitle("DoubletFinder")
ggsave("./doublet_low.pdf", width=5, heigh=4)

data <- doubletFinder(sce1, PCs = 1:dim.usage, pN = 0.25, pK = 0.12, 
                      nExp = nExp_poi.adj, reuse.pANN = FALSE, sct = FALSE)
colnames(data@meta.data)[ncol(data@meta.data)] = "doublet_high"
DimPlot(data, group.by="doublet_high", reduction = "umap",
        cols=c("red","#1bb3b6"), pt.size=0.8) + ggtitle("DoubletFinder")
ggsave("./doublet_high.pdf", width = 6, height = 5.5)

sce_1 <- data
sce_1 <- sce_1[rowSums(sce_1@assays$RNA@counts > 0) >= 5, ]

singlet_sce_1 <- subset(sce_1, subset = doublet_high == "Singlet")
colnames(singlet_sce_1@meta.data)[colnames(singlet_sce_1@meta.data) == "doublet_high"] <- "DF.double"
saveRDS(singlet_sce_1, "./sce.singlet.rds")
sce <- readRDS("./sce.singlet.rds")

length(unique(sce[[]]$RNA_snn_res.0.5))
DimPlot(sce, reduction = "tsne", 
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)

DimPlot(sce, reduction = "umap", 
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)

DimPlot(sce, reduction = "umap",  group.by = "group1",
        cols =  brewer.pal(9, name = "Set1"),
        label = F, repel = F, shuffle = T)
ggsave(filename = "./aorta_fibro_cells_umap_group.pdf", width = 6, height = 4) 

sce1$celltype1 <- sce@meta.data[["celltype"]]
DimPlot(sce, reduction = "umap", group.by = "celltype1",
        cols = colorRampPalette(brewer.pal(9, "Set1"))(13),
        label = T, repel = F, shuffle = T)

DimPlot(sce, reduction = "umap", split.by = "group1", 
        cols = fibro_sub_col,
        label = F, repel = F, shuffle = T, ncol = 4)
ggsave(filename = "./aorta_fibro_cells_umap_group_split4.pdf", width = 14, height = 4) 

DimPlot(sce, reduction = "umap", cols = fibro_sub_col, label = T, pt.size = 1) +
  labs(x = "UMAP_1", y = "UMAP_2",title = "Fibroblast") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
ggsave(filename = "./aorta_sub_fibro_umap.pdf", width = 5, height = 4.5) 

sample.markers <- FindAllMarkers(sce, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
save(sample.markers, file = "FB_subcelltype_markers.Rdata")
top10 <- sample.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top10_table <- unstack(top10, gene ~ cluster)
names(top10_table) <- gsub("X", "cluster", names(top10_table))
write.csv(file="./top10_marker_genes_fibroblast.csv", top10_table, row.names=F)

######## marker gene of each subtype
genes_to_check <- c(
  "CXCL12", "CD36", "APOE", "LPL", "G0S2", "IGFBP3", "ANGPTL4", 
  "ADH1B", "SLPI",  "CLU",  # PRG4+synovial lining Fib
  "MFAP5", "PI16", "CD34",      # Progenitor-like fibroblasts, Pl16+Fib: 0, 11
  # 'MMP11', "COL10A1", "POSTN", "LRRC15", "HOPX",  # Myofibroblasts, LRRC15+Fib
  "IGFBP5", "TIMP1",    # Myofibroblasts, HOPX+Fib
  # "MMP1", "COL7A1", "WNT5A", "ISG15", "IL7R", # Myofibroblasts, MMP1+Fib
  "SFRP4", "SFRP2",      # Myofibroblasts, SFRP2+Fib
  # "CXCL1", "CXCL2", "IL6", # Inflammatory fibroblasts: IL6+Fib
  "CEBPD", # Inflammatory fibroblasts: HGF+Fib
  "CXCL14", # SOX6+epithelial crypt Fib
  "MYH11", "ACTA2", "TAGLN",           #  fibroblast-like cell: 3,
  "CD9", "NFRSF11B", "CLU", "LTBP2", # "ITGA10", "GDF10", 
  "OMD", "COL1A2", "C1S", "GSN", "C1R", "SERPINF1", "CCDC80", "LUM", "DCN", "PLA2G2A",
  "RBP1", # Other fibroblasts: 17 STMN1+proliferative Fib
  "CD74",  # Other fibroblasts: 20  CD74+ap-Fib
  "COL1A1", "COL3A1", "FN1",  "FGL2", "INMT", "DKK3", "TIMP1", # "IL6", 
  "THY1",  "S100A4", "TPM2", "H2AFZ",
  "LAMA2", "FGF7", "LIMCH1",
  "KAZN", "TSHZ2", "NEGR1",
  "PLIN2", "ANKFN1", "KAZN", "ISM1",
  "APBB1IP", "IGF1", "DCLK1", "TGFBR3", "CREB5",
  "GFPT2", "GPRC5A", "RANBP2", "NAV3", "LSAMP",
  "A2M", "APOD", "CFH", "CALD1",
  "RGS6", "PDZRN4", "SLC22A3", "TENM2", "NRP2",
  # "ARHGEF28", "SLC2A1", "DOCK5",
  "MTSS1", "ARHGAP42", "SLC7A2",
  "HTRA3", "LOX", "SCARA5", "GPX3",
  "GFPT2", 
  "COL15A1",    # Progenitor-like fibroblasts, COL15A1+Fib
  "DNAJB1", "MYC", # Inflammatory fibroblasts: HSPA6+Fib
  "CDKN1A", # "IL1A", "IL1B", "CDKN2A", 
  "CD248",
  "WSB1", "DDX17", "CTNNB1", # Other fibroblasts: CTNNB1+Fib
  "PDGFRA"  # "FAP", 
)  

# genes_to_check <- c('ERG', 'KDR', 'TOP2A', 'COL1A1')
genes_to_check <- rev(unique(genes_to_check))

th <- theme(axis.text.x = element_text(angle = 60, hjust=1)) 
DotPlot(sce, features = unique(genes_to_check)) + coord_flip() + th +
  scale_color_gradientn(colours = c("#053061", "#4393C3", "#F7F7F7", "#D6604D", "#67001F"))
# RotatedAxis()   # "white", "#01665E" 
# "#498EA4", "#E54924"
# '#330066','#336699','#66CC66','#FFCC33'
# "#3288BD", "#D53E4F"
ggsave(filename = "./human_aorta_fibro_marker_subtype.pdf", width = 7, height = 17) 

sce <- SetIdent(sce, value = "RNA_snn_res.0.5")
celltype <- data.frame(ClusterID=0:12, celltype= 0:12) 
#定义细胞亚群 
celltype[celltype$ClusterID %in% c(0),2]='FB0'
celltype[celltype$ClusterID %in% c(1),2]='FB1'
celltype[celltype$ClusterID %in% c(2,9),2]='FB2'
celltype[celltype$ClusterID %in% c(3,7),2]='FB3'
celltype[celltype$ClusterID %in% c(4),2]='FB4'
celltype[celltype$ClusterID %in% c(5,6),2]='FB5'
celltype[celltype$ClusterID %in% c(8),2]='FB6'
celltype[celltype$ClusterID %in% c(10,11),2]='FB7'
celltype[celltype$ClusterID %in% c(12),2]='FB8'
table(celltype$celltype)

sce@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  sce@meta.data[which(sce@meta.data$RNA_snn_res.0.5
                       == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(sce@meta.data$celltype)

levels_order <- c("FB0", "FB1", "FB2", "FB3",
                  "FB4", "FB5", "FB6", "FB7", "FB8")  # , "VSMC7", "VSMC8"
sce@meta.data[["celltype"]] <- factor(sce@meta.data[["celltype"]], 
                                        levels = levels_order)
sce <- SetIdent(sce, value = "celltype")
saveRDS(sce1, "./sce1.subtype.rds")

####### AddModuleScore
myofibroblast_genes <- list(c("ACTA2", "TAGLN", "MYH11", "CNN1"))
progenitor_fibroblast_genes <- list(c("PDGFRA", "COL1A1", "COL3A1", "THY1", "CD34"))
inflammatory_fibroblast_genes <- list(c("IL6", "CCL2", "CCL19", "CXCL12", "PTGS2"))
sce <- AddModuleScore(sce, features = myofibroblast_genes, name = "Myofibroblast_Score")
sce <- AddModuleScore(sce, features = progenitor_fibroblast_genes, name = "ProgenitorFibroblast_Score")
sce <- AddModuleScore(sce, features = inflammatory_fibroblast_genes, name = "InflammatoryFibroblast_Score")

avg_scores <- sce@meta.data %>%
  group_by(sce$celltype) %>%
  summarise(
    Myofibroblast_Score = mean(Myofibroblast_Score1),
    ProgenitorFibroblast_Score = mean(ProgenitorFibroblast_Score1),
    InflammatoryFibroblast_Score = mean(InflammatoryFibroblast_Score1)
  )

global_means <- colMeans(avg_scores[, -1]) 

scores <- data.frame(
  CellType = sce@meta.data$celltype,
  MyofibroblastScore = sce@meta.data$Myofibroblast_Score1,
  ProgenitorFibroblastScore = sce@meta.data$ProgenitorFibroblast_Score1,
  InflammatoryFibroblastScore = sce@meta.data$InflammatoryFibroblast_Score1
)
colnames(scores)

scores$CellType <- factor(scores$CellType, 
                          levels = c("FB6", "FB2", "FB5", "FB8", 
                                     "FB1", "FB0", "FB7", "FB3", "FB4"))
global_means

cell_colors <- c(
  "FB0" = "#E64B35FF", "FB1" = "#4DBBD5FF", "FB2" = "#00A087FF",
  "FB3" = "#3C5488FF", "FB4" = "#F39B7FFF", "FB5" = "#8491B4FF",
  "FB6" = "#91D1C2FF", "FB7" = "#DC0000FF", "FB8" = "#7E6148FF"
)

ggplot(scores, aes(x = CellType, y = ProgenitorFibroblastScore, fill = CellType)) +
  scale_fill_manual(values = cell_colors) +   
  geom_violin(alpha = 1.5, color = NA) +  
  theme_classic() +
  labs(x = " ", y = " ") +
  geom_hline(yintercept = global_means[2], linetype = "dashed", color = "black", size = 0.5)   # 添加虚线
ggsave("violin_plot_ProgenitorFibroblast_score.pdf", height = 2, width = 5)

colnames(data)[1] <- 'celltype'
rownames(data) <- data$celltype
data <- data[,-1]
pheatmap(data)

ggplot(scores, aes(x = CellType, y = SynthesisScore, fill = CellType)) +
  scale_fill_manual(values = vsmc_sub_col) + 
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

meta_data <- sce@meta.data
# 计算各 group 中各 celltype 的细胞数目
cell_counts <- meta_data %>%
  group_by(group1, celltype) %>%
  summarise(n = n()) %>%
  ungroup()
# 计算每个 group 内 celltype 的比例（Fraction of cells）
cell_counts <- cell_counts %>%
  group_by(group1) %>%
  mutate(fraction = n / sum(n)) %>%
  ungroup()
# 按指定顺序排序 celltype
celltype_levels <- c("FB6", "FB2", "FB5", "FB8", "FB1", "FB0", "FB7", "FB3", "FB4")
cell_counts$celltype <- factor(cell_counts$celltype, levels = celltype_levels)

palette <- brewer.pal(9, "YlGnBu")
p <- ggplot(cell_counts, aes(x = celltype, y = group1)) +
  geom_point(aes(size = fraction, color = fraction), alpha = 0.8) +
  scale_size(range = c(2, 10)) +  # 调整气泡大小范围
  scale_color_gradientn(colors = palette) +
  # scale_color_gradient(low = "#FBFAED", high = "#0078B7") +  # 气泡颜色渐变
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.title=element_text(size=12, color="black"), # x,y轴名设置
        axis.text = element_text(size=12, color="black"), # x,y轴文本设置
        axis.text.x = element_text(size=12, angle = 60, vjust = 1, hjust = 1),
        panel.border = element_rect(color = "black", size = 1)) +
  labs(x = "Cell Type", y = "Group", size = "Fraction of cells", color = "Fraction")
ggsave("frequency_of_FBs.pdf", height = 3.2, width = 7)

######### 特定亚群的富集分析 valcano plot ##########
library(readxl)
library(dplyr)

table(sce$group)
sce@meta.data[["group"]][sce@meta.data[["group"]] == "descending aorta"] <- "Normal"
sce@meta.data[["group.celltype"]] <- paste(sce@meta.data[["group"]], sce@meta.data[["celltype"]], sep = "_")
sce <- SetIdent(sce, value = sce@meta.data[["group.celltype"]])
saveRDS(sce, "./sce_FB.rds")
levels(sce)

taa_normal_fb5 <- FindMarkers(sce, ident.1 = "TAA_FB5", ident.2 = "Normal_FB5")
colnames(taa_normal_fb5)

need_DEG <- taa_normal_fb5

avg_log2FC_cutoff = 1
p_val_adj_cutoff = 0.05
need_DEG$regulate <- ifelse(need_DEG$p_val_adj > 0.05, "unchanged",
                                 ifelse(need_DEG$avg_log2FC >= 1, "up-regulated",
                                        ifelse(need_DEG$avg_log2FC <= -1, "down-regulated", "unchanged")))
table(need_DEG$regulate)
need_DEG$gene <- rownames(need_DEG)
write.csv(need_DEG, "./taa_normal_fb5.csv")
need_DEG <- read.csv("./taa_normal_fb5.csv")
table(need_DEG$regulate)
title <- paste0(' Up :  ',nrow(need_DEG[need_DEG$regulate == 'up-regulated',]) ,
                '\n Down : ',nrow(need_DEG[need_DEG$regulate =='down-regulated',]))

top_up <- need_DEG %>% filter(avg_log2FC > 0) %>%
  arrange(desc(avg_log2FC)) %>% head(50)
top_down <- need_DEG %>% filter(avg_log2FC < 0) %>%
  arrange(avg_log2FC) %>% head(50)
top_genes <- bind_rows(top_up, top_down)
top_genes <- top_genes[!grepl("^(AC0|AC1|RP11-|RP5-|LINC|AL|CH507|MT-|LINC|CH17|AP|CR|AC)", rownames(top_genes)), ]
# top_genes <- top_genes[,c(2,5,7)]

g <- ggplot(data <- need_DEG, aes(x=avg_log2FC, y=-log10(p_val_adj), 
                               color=regulate)) + 
  geom_point(alpha=0.4, size=1) +
  theme_classic( base_line_size = 0.5 ) + # 坐标轴的粗细，无网格线
  xlab("Log2 ( FoldChange )") + ylab("-Log10 ( P.adjust )") +
  ggtitle( title ) + scale_colour_manual(values = c("navy", "#00000033", "firebrick3"))+
  geom_vline(xintercept = c(-avg_log2FC_cutoff, avg_log2FC_cutoff), lty=4,col="grey",lwd=0.5) +
  geom_hline(yintercept = -log10(p_val_adj_cutoff),lty=4,col="grey",lwd=0.5) +
  geom_text_repel(data = top_genes, aes(label = gene),  # 标注基因名
                  size = 4, max.overlaps = 18, color = "black") +
  theme(axis.title.x = element_text(size = 10,  color = "black",face = "bold"),
        axis.title.y = element_text(size = 10,  color = "black", face = "bold"),
        axis.text.x = element_text(size = 10,  # 修改X轴上字体大小，
                                   color = "black", # 颜色
                                   face = "plain", 
                                   vjust = 0.5, hjust = 0.5,  angle = 0), #角度
        axis.text.y = element_text(size = 10, color = "black", face = "plain", 
                                   vjust = 0.5, hjust = 0.5, angle = 0),
        plot.title = element_text(vjust = -16), 
        plot.margin=unit(c(2,2,2,2),'lines'), #上右下左
        legend.title = element_blank(), #不显示图例标题
        legend.text = element_text(color="black", # 设置图例标签文字
                                   size = 10, face = "plain"),
        legend.position = "right")  #图例位置
g
ggsave(g, filename = './taa_normal_fb5_volcano.pdf', width = 7, height = 6)

top_genes$p_val_adj[top_genes$p_val_adj == 0] <- 1e-10

######### 特定亚群的富集分析GO和KEGG ##########
load("./cosg_celltype_marker_cosg.Rdata")
fb3 <- marker_cosg[["names"]][["FB3"]]
# Endo细胞两组的差异基因GO富集
ego_ALL <- enrichGO(gene = fb3, OrgDb = 'org.Hs.eg.db', 
                    keyType = 'SYMBOL', ont = "ALL", pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05, qvalueCutoff  = 0.05)
ego_all <- data.frame(ego_ALL)
# 按行替换 geneID 列中的 “/” 为 “,”
ego_all$geneID <- sapply(ego_all$geneID, function(x) gsub("/", ", ", x))
write.csv(ego_all, "./FB3_go_plot.csv")

library(ggplot2)
library(cols4all)
dt <- ego_all
colnames(dt)
p <- ggplot() + geom_bar(data = dt,
                         aes(x = -log10(p.adjust), y = Description, fill = ONTOLOGY),
                         width = 0.5, #柱子宽度调整
                         stat = 'identity') +
  theme_classic()
p
p1 <- p + scale_x_continuous(expand = c(0,0))
p1
p2 <- p1 + theme(axis.text.y = element_blank()) + 
  geom_text(data = dt,
            aes(x = 0.1,
                y = Description,
                label = Description),
            size = 4.5,
            hjust = 0) 
p2

p3 <- p2 + geom_text(data = dt,
                     aes(x = 0.1, y = Description, label = geneID, color = ONTOLOGY),
                     size = 4,
                     fontface = 'italic', 
                     hjust = 0,
                     vjust = 2.3) 
p3
p4 <- p3 + labs(x = '-Log10 (p.adjust)',
                y = 'GO enrichment pathway') 
p4

mytheme <- theme(
  legend.position = 'none',
  plot.title = element_text(size = 14, face = 'bold'),
  axis.title = element_text(size = 15),
  axis.text = element_text(size = 13),
  axis.ticks.y = element_blank())
p5 <- p4 + mytheme
p5


mycol2 <- c4a('classic10', 4)
mycol2 <- c("#44B0B5", "#A6D7DB", "#F5C161", "#DFCC8F")

p5 + scale_fill_manual(values = alpha(mycol2, 0.66)) +
  scale_color_manual(values = mycol2)
ggsave("./FB1_GO.pdf", width = 8, height = 6)
p5 + scale_fill_manual(values = alpha(mycol4, 0.8)) +
  scale_color_manual(values = mycol3)
p5
ggsave("./FB1_GO.pdf", width = 6, height = 4.5)


######### easybio 亚群注释测试 ##########
library(easybio)
sample.markers <- FindAllMarkers(sce)
marker <- matchCellMarker2(marker = sample.markers, n = 50, spc ='Human')[, head(.SD,2), by=cluster]
plotPossibleCell(marker)
ggsave(filename = "./easybio_celltype.pdf", width = 7, height = 6) 

######### EasyCellType 亚群注释测试 ##########
library(EasyCellType)
library("org.Hs.eg.db")
library(AnnotationDbi)
library(dplyr)

markers <- FindAllMarkers(sce, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25)
markers <- sample.markers
markers$entrezid <- mapIds(org.Hs.eg.db,
                           keys=markers$gene, #Column containing Ensembl gene ids
                           column="ENTREZID",
                           keytype="SYMBOL",
                           multiVals="first")
markers <- na.omit(markers)
markers_sort <- data.frame(gene=markers$entrezid, cluster=markers$cluster,
                           score=markers$avg_log2FC) %>% group_by(cluster) %>%
  mutate(rank=rank(score), ties.method="random") %>% arrange(desc(rank))
input.d <- as.data.frame(markers_sort[, 1:5])
annot.GSEA <- easyct(input.d, db="cellmarker", species="Human",
                     tissue=c("Blood", "Peripheral blood", "Blood vessel",
                              "Umbilical cord blood", "Venous blood"), p_cut=0.3,
                     test="GSEA")
plot_dot(test="GSEA", annot.GSEA)
ggsave(filename = "./EasyCellType_celltype.pdf", width = 7, height = 6) 

th <- theme(axis.text.x = element_text(angle = 60, hjust=1)) 
library(patchwork)
p_all_markers <- DotPlot(sce, features = unique(genes_to_check), group.by = 'celltype') + 
  coord_flip() + th +
  scale_color_gradientn(colours = c("#053061", "#4393C3", "#F7F7F7", "#D6604D", "#67001F"))
ggsave(p_all_markers, filename = './markers_by_subtype.pdf', width = 7, height = 12)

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
ggsave(filename = "./aorta_fibro_subtype_umap.pdf", width = 4.8, height = 4) 

DimPlot(sce, reduction = "tsne", group.by = "celltype", label = T, pt.size = 1,
        cols = vsmc_sub_col) +
  labs(x = "tSNE_1", y = "tSNE_2",title = "VSMC") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
ggsave(filename = "./aorta_vsmc_subtype_tsne.pdf", width = 4.6, height = 4)

FeaturePlot(sce, features = c("SGCD"
 # "VWF", "PECAM1", "VIM", "PGF", "CDH5", "ICAM2", "ICAM1", "TIE1", "POSTN"
  ),  reduction = "umap", ncol = 1, label.size = 3, cols = brewer.pal(9, name = "RdPu")) +
  theme(panel.border = element_rect(fill=NA,color="black", size=1), # , linetype="solid"
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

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
                                  colors_use = colorRampPalette(c("#FFF7F3", "#F768A1", "#49006A"))(50),
                                  features = gene[i]) + NoAxes() 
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
# mycol <- pal_npg()(8)
# mycol <- hue_pal()(9)
mycol1 <- pal_npg()(9)
?ggsci::pal_lancet
mycol2 <- pal_lancet(palette = c("lanonc"), alpha = 1)(6)
show_col(mycol2)
pal_lancet()(9)
pal_uchicago()(9)

pdf('./marker_heatmap.pdf', width = 6, height = 12)
averageHeatmap(object = sce, markerGene = genes_to_check,
               # cluster_columns = FALSE,
               annoCol = TRUE,
               myanCol = mycol1, 
               cluster_rows = TRUE
               )
dev.off()

library(ClusterGVis)
library(org.Hs.eg.db)

top200 <- sample.markers %>% group_by(cluster) %>% top_n(n = 200, wt = avg_log2FC)
marker_genes <- sample.markers[rownames(sample.markers) %in% genes_to_check,]
st.data <- prepareDataFromscRNA(object = sce,
                                diffData = top200,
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
           annoTerm.data = enrich_all,
           line.side = "left",
           cluster.order = c(1:7),
           go.col = rep(jjAnno::useMyCol("stallion", n=7), each=7),
           add.bar = T)
dev.off()

table(sce@meta.data$group1)
count_table <- table(sce@meta.data$celltype, sce@meta.data$group1)
count_table
write.csv(count_table, "./fibro_cells_disease_cluster_count.csv")
count_data <- read.csv("./fibro_cells_disease_cluster_ratio.csv")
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
  geom_stratum(width = 0.6, color='white')+         
  geom_alluvium(alpha = 0.4, width = 0.6, color='white', linewidth = 1,  curve_type = "linear")+  
  scale_fill_manual(values = fibro_sub_col) +               
  labs(x = "", y = "Fibroblast subtype ratio")+ 
  theme_bw()+ 
  theme(panel.grid = element_blank(),
        axis.title=element_text(size=14,color="black"), 
        axis.text = element_text(size=14,color="black"),
        axis.text.x = element_text(size=14, angle = 60, vjust = 1, hjust = 1),
        panel.border = element_rect(color = "black", size = 1)) 
ggsave(filename = "./group_ratio_in_each_sub_FB_cell.pdf", width = 5, height = 6)

Genus <- ggplot(data=data, aes(patients, value, fill= Celltype))+
  geom_bar(stat="identity",position="stack",
           color="white", 
           width=0.6,
           size=0.25)+
  scale_fill_manual(values = vsmc_sub_col)+
  labs(x = "", y = "VSMC subtype ratio")+ 
  theme_bw()+ 
  theme(panel.grid = element_blank(),
        axis.title=element_text(size=14,color="black"),
        axis.text = element_text(size=14,color="black"), 
        axis.text.x = element_text(size=14, angle = 60, vjust = 1, hjust = 1),
        panel.border = element_rect(color = "black", size = 1)) 
Genus
ggsave(filename = "./group_number_in_each_sub_fibro_cell.pdf", width = 5, height = 6)

meta_data <- sce@meta.data
cell_counts <- meta_data %>%
  group_by(celltype, group1) %>%
  summarise(count = n(), .groups = 'drop')
cell_proportions <- cell_counts %>%
  group_by(celltype) %>%
  mutate(percentage = count / sum(count) * 100)

################## nichenetr ##################
devtools::install_github("saeyslab/nichenetr")

library(nichenetr) 
library(Seurat)
library(SeuratObject)
library(tidyverse)

seuratObj <- readRDS("./sce_FB.rds")
Idents(seuratObj) <- seuratObj$celltype
levels(seuratObj@active.ident)

# 加载NicheNet软件自带的数据库
# 记载配体-靶基因数据
ligand_target_matrix <- readRDS("./nichenetr_files/ligand_target_matrix_nsga2r_final.rds")
ligand_target_matrix[1:5,1:5]
# 加载受配体网络数据
lr_network <- readRDS("./nichenetr_files/lr_network_human_21122021.rds")
head(lr_network)
# 加载权重网络数据
weighted_networks <- readRDS("./nichenetr_files/weighted_networks_nsga2r_final.rds")
head(weighted_networks$lr_sig)
head(weighted_networks$gr)

seuratObj$group2 <- seuratObj$group
table(seuratObj$group2)
seuratObj@meta.data$group2[seuratObj@meta.data$group2 == 'AAA'] <- 'AAA_AD'
# seuratObj@meta.data$group2[seuratObj@meta.data$group2 == 'TAA'] <- 'diseases'
seuratObj@meta.data$group2[seuratObj@meta.data$group2 == 'AD'] <- 'AAA_AD'

# 进行一步法的NicheNet分析，查看"CD4 T","Treg", "Mono", "NK", "B", "DC"细胞对于CD8 T的通讯
nichenet_output <- nichenet_seuratobj_aggregate(
  seurat_obj = seuratObj, 
  receiver = "FB4", 
  condition_colname = "group2", 
  condition_oi = "AAA_AD", 
  condition_reference = "Normal", 
  sender = c("FB0", "FB1", "FB2", "FB3", 
             "FB4", "FB5", "FB6", "FB7", "FB8"),
  ligand_target_matrix = ligand_target_matrix, 
  lr_network = lr_network, 
  weighted_networks = weighted_networks,
  top_n_ligands = 10,
  top_n_targets = 50
  )

nichenet_output %>% names() 

nichenet_output$ligand_activities
nichenet_output$top_ligands
nichenet_output$top_targets
nichenet_output$ligand_expression_dotplot
nichenet_output$ligand_differential_expression_heatmap

nichenet_output$ligand_target_matrix %>% .[1:10,1:6]
nichenet_output$ligand_target_df %>% head
nichenet_output$top_targets

nichenet_output$ligand_target_heatmap
DotPlot(seuratObj %>% subset(idents = "FB5"),
        features = nichenet_output$top_targets %>% rev(),
        split.by = "group") +
  RotatedAxis()

VlnPlot(seuratObj %>% subset(idents = "CD8 T"),
        features = c("Zbp1","Ifit3","Irf7"),
        split.by = "aggregate",
        pt.size = 0,
        combine = FALSE)

nichenet_output$ligand_activity_target_heatmap +
  theme(axis.text.x = element_text(size = 12, colour = "black", angle = 45, hjust = 1),  # X轴字体
        axis.text.y = element_text(size = 12, colour = "black"),  # Y轴字体
        plot.title = element_text(size = 14, colour = "black"))

nichenet_output$ligand_activity_target_heatmap +
  theme(axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),  # X轴字体
        axis.text.y = element_text(size = 14, colour = "black"),  # Y轴字体
        plot.title = element_text(size = 14, colour = "black"))

nichenet_output[["ligand_target_heatmap"]] +
  theme(axis.text.x = element_text(size = 13, colour = "black", angle = 45, hjust = 1),  # X轴字体
        axis.text.y = element_text(size = 13, colour = "black"),  # Y轴字体
        plot.title = element_text(size = 13, colour = "black"))

ggsave("./nichenet_target_fb4.pdf", width = 10, height = 4.5)

t <- nichenet_output$ligand_target_df
nichenet_output$ligand_target_heatmap
nichenet_output$ligand_target_heatmap + 
  scale_fill_gradient2(low = "whitesmoke",  high = "royalblue") + 
  theme(
    axis.title=element_text(size=13,color="black"), 
    axis.text = element_text(size=12,color="black")) 
ggsave("Heatmap_ligand-target2.pdf", width = 12, height = 7)
# 推荐受配体结合
nichenet_output$ligand_receptor_heatmap

############################# scenic ##########################
sce1 <- readRDS("./sce_FB.rds")
sce2 <- subset(sce1, features = rownames(sce1)[Matrix::rowSums(sce1@assays$RNA@counts > 0) > 50])
cell_percentage <- Matrix::rowSums(sce2@assays$RNA@counts > 0) / ncol(sce2)
range(cell_percentage) # 0.0005107252 0.9063979942
sce2 <- subset(sce2, features = rownames(sce2)[cell_percentage > 0.05])
write.csv(t(as.matrix(sce2@assays$RNA@counts)),file = "for.scenic.csv")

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
loom <- open_loom('./fb_pyscenic/out_SCENIC.loom') 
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
sce <- readRDS("sce_FB.rds")  
seurat.data <- sce
Idents(seurat.data) <- sce$group
DimPlot(seurat.data, reduction = "umap", label=T ) 
sub_regulonAUC <- regulonAUC[,match(colnames(sce),colnames(regulonAUC))]
dim(sub_regulonAUC)
sce 
#确认是否一致
identical(colnames(sub_regulonAUC), colnames(sce))

cellClusters <- data.frame(row.names = colnames(sce), 
                           seurat_clusters = as.character(sce$seurat_clusters))
cellTypes <- data.frame(row.names = colnames(sce), celltype = sce$group)
head(cellTypes)
head(cellClusters)
sub_regulonAUC[1:4,1:4] 

save(sub_regulonAUC, cellTypes, cellClusters, sce, file = 'group_for_rss_and_visual.Rdata')
load("./group_for_rss_and_visual.Rdata")
regulonsToPlot = c('JUN(+)', 'ETS1(+)', 'CEBPB(+)')
regulonsToPlot %in% row.names(sub_regulonAUC)
seurat.data@meta.data <- cbind(seurat.data@meta.data ,t(assay(sub_regulonAUC[regulonsToPlot,])))

# Vis
p1 = DotPlot(seurat.data, features = unique(regulonsToPlot)) + RotatedAxis()
p2 = RidgePlot(seurat.data, features = regulonsToPlot , ncol = 2) 
p3 = VlnPlot(seurat.data, features = regulonsToPlot,pt.size = 0)
p4 = FeaturePlot(seurat.data, features = regulonsToPlot, reduction = "umap")
wrap_plots(p1,p2,p3,p4)

### TF活性均值
selectedResolution <- "celltype" # select resolution
cellsPerGroup <- split(rownames(cellTypes), 
                       cellTypes[,selectedResolution])
sub_regulonAUC <- sub_regulonAUC[onlyNonDuplicatedExtended(rownames(sub_regulonAUC)),] 
dim(sub_regulonAUC)

regulonActivity_byGroup <- sapply(cellsPerGroup, function(cells) 
  rowMeans(getAUC(sub_regulonAUC)[,cells]))

regulonActivity_byGroup_Scaled <- t(scale(t(regulonActivity_byGroup),
                                          center = T, scale=T)) 
dim(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled <- as.data.frame(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled <- na.omit(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled$tf <- rownames(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled$tf <- gsub("\\(\\+\\)", "", regulonActivity_byGroup_Scaled$tf)
write.csv(regulonActivity_byGroup_Scaled, "./regulonActivity_by_Group.csv")

regulonActivity_byGroup_Scaled <- read.csv("./regulonActivity_by_Group.csv", row.names = 1)
regulonActivity_byGroup_Scaled <- regulonActivity_byGroup_Scaled[,1:4]

regulonActivity_byGroup_Scaled <- as.matrix(regulonActivity_byGroup_Scaled)

library(ComplexHeatmap)
library(circlize)

Heatmap(regulonActivity_byGroup_Scaled,  
        name = "z-score",  
        col = colorRamp2(seq(from=-2,to=2,length=11), rev(brewer.pal(11, "Spectral"))),  
        show_row_names = TRUE, 
        show_column_names = TRUE,
        row_names_gp = gpar(fontsize = 12),
        clustering_method_rows = "ward.D2",
        clustering_method_columns = "ward.D2", 
        row_title_rot = 0,  
        cluster_rows = TRUE,  
        cluster_row_slices = FALSE,  
        cluster_columns = FALSE)

regulonActivity_byGroup_Scaled <- t(regulonActivity_byGroup_Scaled)
regulonActivity_byGroup_Scaled <- as.data.frame(regulonActivity_byGroup_Scaled)
class(regulonActivity_byGroup_Scaled)
mat <- as.matrix(top_regulon_activity)
get_top_min_max <- function(column) {
  top5_max <- names(sort(column, decreasing = TRUE)[1:5])
  top5_min <- names(sort(column, decreasing = FALSE)[1:5])
  c(top5_max, top5_min)
}
selected_regulons <- unique(unlist(apply(mat, 2, get_top_min_max)))
top_regulon_activity <- mat[selected_regulons, ]

pheatmap(top_regulon_activity, 
         cluster_rows = TRUE,   # 行聚类
         cluster_cols = TRUE,   # 列聚类
         scale = "row",         # 行归一化
         main = "Top 3 Regulons in Each Cell Type",
         show_rownames = TRUE,  # 显示行名
         show_colnames = TRUE)

top_regulon_activity <- t(top_regulon_activity)
library(ComplexHeatmap)
pdf("./top5_regulon_activity_pergroup.pdf", width = 4.5, height = 7)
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

# RSS dotplot可视化
selectedResolution <- "celltype"
rss <- calcRSS(AUC=getAUC(sub_regulonAUC), 
               cellAnnotation=cellTypes[colnames(sub_regulonAUC), selectedResolution]) 
rss <- na.omit(rss) 
rssPlot <- plotRSS(rss,
                   zThreshold = 2,
                   cluster_columns = FALSE,
                   order_rows = TRUE, # 设定调控子的阈值，默认1
                   thr=0.1, # 阈值参数，用于过滤 RSS 值。默认0.01
                   varName = "cellType",
                   col.low = '#330066',
                   col.mid = '#66CC66',
                   col.high = '#FFCC33'
)
rssPlot$plot
plotly::ggplotly(rssPlot$plot)

# 2.rank图
for (i in unique(cellAnnotation)) {  
  pdf(paste0('RSS_plot_',i,'.pdf'),width = 8, height = 8)  
  print(plotRSS_oneSet(rss, setName = i) )  
  dev.off()}

cowplot::plot_grid(plotRSS_oneSet(rss,
                                  setName = table(seurat.data@active.ident)[7]%>%names(),n=5),
                   NULL,NULL,nrow = 2,byrow = T)

#### COSG: 使用COSG寻找差异基因
pro = 'cosg_celltype_'
library(COSG)
marker_cosg <- cosg(sce, groups='all', assay='RNA',
  slot='data', mu=1, n_genes_user=100)
save(marker_cosg, file = paste0(pro, 'marker_cosg.Rdata'))

x_BP <- compareCluster(marker_cosg[[1]], fun='enrichGO', OrgDb = 'org.Hs.eg.db', 
                       keyType = 'SYMBOL', ont="ALL")

p <- dotplot(x_BP, showCategory=5, label_format=50) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size = 20),
        axis.text.y = element_text(size=18),
        panel.spacing = unit(7, "mm")) + 
  scale_fill_gradientn(colours = c("#276419", "#E6F5D0")) # "#330066", "#FFCC33"
p
ggsave(p, filename = './fibro_cosg_go_top5.pdf', width = 12, height = 12)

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
x2 <- compareCluster(gene, fun ="enrichKEGG", organism ='hsa', 
                     pvalueCutoff = 0.05)
# save(x2, file = "enrichKEGG.Rdata")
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
ggsave(KEGG_plot, filename = './fibro_cosg_KEGG_top7.pdf', width = 12, height = 15)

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
compare_results$geneSYMBOL <- lapply(compare_results$geneID_list, convert_to_symbol)
compare_results$geneSYMBOL <- sapply(compare_results$geneSYMBOL, function(x) paste(na.omit(x), collapse = ","))
compare_results$geneID_list <- NULL
class(compare_results)

df <- read.csv("./FB1_2_5_go_kegg_plot.csv")
duplicated(df$ID)
df <- df[df$Cluster %in% c("FB1", "FB2", "FB5"), ]
# 计算 -log10(qvalue) 作为富集显著性指标
df$logQ <- -log10(df$p.adjust)

df_top10 <- df %>%
  group_by(Cluster) %>%
  slice_min(p.adjust, n = 15) %>%  
  ungroup()


df_expanded <- read.csv("./fb0_fb1_fb2_GO_KEGG.csv")

ggplot(df_expanded, aes(x = fct_reorder(Description, logQ), y = logQ, fill = Cluster)) +
  geom_bar(stat = "identity", width = 0.8) +
  coord_flip() +  # 旋转横坐标
  facet_grid(. ~ Cluster, scales = "free_x", space = "free") +  # 按细胞亚群分面显示
  scale_fill_manual(values = c("#4DBBD5FF", "#00A087FF", "#8491B4FF") ) +  # fibro_sub_col,颜色自定义
  labs(title = "",  x = " ", y = "-log10(qvalue)",
       fill = "Cell Subtype") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 13, color = "black"),
        axis.text.x = element_text(size = 11, color = "black"),
        legend.position = "none",
        strip.text = element_text(size = 12, face = "bold", color = "black"))
ggsave("fb1_fb2_fb5_GO_KEGG.pdf", width = 11, height = 10)

