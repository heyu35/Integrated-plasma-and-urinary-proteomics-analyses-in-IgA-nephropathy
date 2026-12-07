library(remotes)
library(ggplot2)
library(limma)
library(pheatmap)
library(tidyr)
library(stringr)
library(ggpubr)
library(survival)
library(survminer)
library(timeROC)
library(rms)
library(forestplot)
library(devtools)
library(clusterProfiler)
library(org.Hs.eg.db)
library(DOSE)
library(enrichplot)
library(limma)
library(ggpubr)
library(grid)
library(data.table)
library(readxl)
#install.packages("dplyr", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
library(dplyr)
library(RColorBrewer)
library(harmony)
library(meta)
library(metafor)
library(BiocManager)
library(DESeq2)
library(edgeR)
library(AUCell)
library(GSVA)
library(immunedeconv)
library(ReactomePA)
library(ComplexHeatmap)
library(Seurat)
library(DoubletFinder)
library(irGSEA)
library(msigdbr)
library(monocle)
library(SCopeLoomR)
library(GENIE3)
library(RcisTarget)
library(SCENIC)
library(KernSmooth)
library(plotly)
library(BiocParallel)
library(patchwork)
library(circlize)
library(SingleR)
library(celldex)
library(Seurat)
library(dplyr)
library(ggplot2)
setwd("/Users/heyu/Desktop/单细胞测序/igan")
all_data <- readRDS("all_data.rds")
colnames(all_data@meta.data)
table(all_data$Type_1)
table(all_data$Type_2)
obj <- subset(all_data, subset = Type_1 %in% c(
  "EP_IgAN", "EP_Norm",
  "LP_IgAN", "LP_Norm"))
obj$Disease <- ifelse(grepl("IgAN", obj$Type_1), "IgAN", "Norm")
Idents(obj) <- obj$Disease
table(Idents(obj))
DimPlot(obj, group.by = "Disease")
set.seed(123)
VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1)
FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + geom_smooth(method = "lm")
FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt")
obj <- subset(obj, 
              subset = nFeature_RNA > 400 &   
                nFeature_RNA < 4500 &     
                nCount_RNA > 800 &        
                nCount_RNA < 20000 &      
                percent.mt < 8 &         
                percent.HB < 0.5)        
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
obj <- ScaleData(obj, 
                 vars.to.regress = c("percent.mt", "percent.HB", "nCount_RNA"), 
                 verbose = FALSE)
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
ElbowPlot(obj, ndims = 50)
obj <- FindNeighbors(obj, dims = 1:30, k.param = 20)
obj <- FindClusters(obj, resolution = 0.6)   
sweep.res <- paramSweep(obj, PCs = 1:30, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
best.pK <- as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
nExp_poi <- round(0.06 * nrow(obj@meta.data))         
homotypic.prop <- modelHomotypic(obj$seurat_clusters)
nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
obj <- doubletFinder(obj, PCs = 1:30, pN = 0.25, pK = best.pK,
                     nExp = nExp_poi.adj, sct = FALSE)
colname <- grep("DF.classifications", colnames(obj@meta.data), value = TRUE)
obj <- obj[, obj@meta.data[[colname]] == "Singlet"]
obj <- RunUMAP(obj, dims = 1:30, min.dist = 0.3, spread = 1)
obj <- FindNeighbors(obj, dims = 1:30, k.param = 20)   
obj <- FindClusters(obj, resolution = 0.6)             
obj <- RunUMAP(obj, 
               dims = 1:30, 
               n.neighbors = 40,      
               min.dist = 0.1,       
               spread = 0.8,          
               metric = "euclidean") 
DimPlot(obj, reduction = "umap", label = TRUE, label.size =5, repel = TRUE)
markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
write.csv(markers,"markers_ileum.csv")
top10 <- markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))
write.csv(top10, "top10_markers_per_cluster.csv", row.names = FALSE)
DoHeatmap(obj, features = top10$gene) + NoLegend()
obj$celltype <- as.character(obj$seurat_clusters)
obj$celltype <- dplyr::recode(obj$celltype,
                              "0" = "B cells",
                              "1" = "B cells",
                              "7" = "B cells",
                              "3" = "Plasma cells",
                              "6" = "Plasma cells",
                              "13" = "Plasma cells",
                              "2" = "T cells",
                              "4" = "T cells",
                              "10" = "T cells",
                              "8" = "Macrophages",
                              "5" = "Fibroblasts",
                              "9" = "Proliferating cells",
                              "11" = "Endothelial cells",
                              "14" = "Endothelial cells",
                              "16" = "Endothelial cells",
                              "12" = "Enterocytes",
                              "15" = "Smooth muscle / Pericytes",
                              "17" = "Mast cells",
                              "18" = "Enteric glia")
table(obj$celltype)
DimPlot(obj, group.by = "celltype", label = TRUE, repel = TRUE, 
        label.size = 5, raster = FALSE)+
  theme(axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size = 18)) 
saveRDS(obj, file = "IgAN_Gut_obj.rds")
obj <- readRDS("IgAN_Gut_obj.rds")
top <- markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC) %>%        
  arrange(cluster, desc(avg_log2FC)) %>%
  pull(gene) %>%
  unique()
classic_markers <- list(
  "B cells"               = c("MS4A1", "CD79A"),
  "T cells"               = c("CD3D", "CD3E"),
  "Plasma cells"          = c("JCHAIN",  "IGHA1", "IGHG1"),
  "Macrophages"           = c("C1QA", "CD68",  "CD14"),  
  "Fibroblasts"           = c("DCN", "LUM"),
  "Enterocytes"           = c("FABP1", "KRT19"),
  "Smooth muscle / Pericytes" = c("ACTA2", "TAGLN", "MYH11"),
  "Endothelial cells"     = c("PECAM1", "CDH5",  "KDR"),
  "Mast cells"            = c("TPSAB1", "TPSB2"),
  "Proliferating cells"   = c("MKI67", "TOP2A"),
  "Enteric glia"          = c("PLP1", "SOX10"))
ordered_celltypes <- names(classic_markers)
gene_list <- unlist(classic_markers, use.names = FALSE)
gene_list <- unique(gene_list)  
obj$celltype <- factor(obj$celltype, levels = ordered_celltypes)
DotPlot(obj, 
        features = gene_list, 
        group.by = "celltype",     
        cols = c("lightgrey", "#FF4B4B"), 
        dot.scale = 4) +                  
  coord_flip() +                          
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        legend.text = element_text(size=9),
        legend.title = element_text(size=9)) 
Idents(obj) <- "celltype"
obj_sub <- subset(obj, 
                  idents = c("B cells","Endothelial cells","Enterocytes" ,
                             "Fibroblasts","Macrophages","Plasma cells","T cells"))
dim_colors <- scales::hue_pal()(length(levels(obj_sub)))   
names(dim_colors) <- levels(obj_sub)                    
print(dim_colors)
classic_markers <- list(
  "B cells"               = c("MS4A1", "CD79A", "BANK1"),
  "T cells"               = c("CD3D", "CD3E", "CD2"),
  "Plasma cells"          = c("JCHAIN",  "IGHA1", "IGHG1"),
  "Macrophages"           = c("C1QA", "CD68",  "CD14"),  
  "Fibroblasts"           = c("DCN", "LUM"),
  "Enterocytes"           = c("FABP1", "KRT19"),
  "Smooth muscle / Pericytes" = c("ACTA2", "TAGLN", "MYH11"),
  "Endothelial cells"     = c("PECAM1", "CDH5",  "KDR"),
  "Mast cells"            = c("TPSAB1", "TPSB2"),
  "Proliferating cells"   = c("MKI67", "TOP2A"),
  "Enteric glia"          = c("PLP1", "SOX10"))
markers_to_plot <- c(
  "MS4A1", "CD79A",        
  "CD3D", "CD3E",        
  "JCHAIN",  "IGHA1", "IGHG1",        
  "C1QA", "CD68",  "CD14",
  "DCN", "LUM",          
  "FABP1", "KRT19",       
  "PECAM1", "CDH5",  "KDR")
dim_colors<-c("#F8766D","#C58E32","#9D9F3B","#56AD7B","#54B0B6","#52A2D9")
obj_sub <- subset(obj, 
                  idents = c("Endothelial cells","Enterocytes" ,
                             "Fibroblasts","Smooth muscle / Pericytes"))
p<-DotPlot(obj_sub, 
        features = c("AHNAK","LRBA","PTPRG","RNASE1","COL15A1","LCN2","PIGR",
                     "DSG2","ADAMDEC1","TPM1","NBL1","IGKC","FAM3C","A2M","COL6A3"), 
        group.by = "celltype",     
        cols = c("lightgrey", "#FF4B4B"), 
        dot.scale = 6) +                  
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.y = element_text(size = 12)) 
p
ggsave(p,filename="/Users/heyu/Desktop/单细胞测序/igan/ileum/marker_ileumcells.pdf",width = 10,height = 3.5)
protein<-read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/tissue expression/ARCHS4_Tissues_table.xlsx")
features<-as.character(protein$gene)
setwd("/Users/heyu/Desktop/单细胞测序/igan/ileum/")
FeaturePlot(obj, features = features,ncol = 6)
table(obj$celltype)
cell_types <- c(
  "B cells", "Endothelial cells","Enteric glia","Enterocytes","Fibroblasts",
  "Macrophages","Mast cells","Plasma cells","Proliferating cells","Smooth muscle / Pericytes","T cells")
Idents(obj) <- "celltype"
all_results <- list()

for (ct in cell_types) {
  if (!ct %in% levels(Idents(obj))) next
  sub_obj <- subset(obj, idents = ct)
  if (!all(c("IgAN", "Norm") %in% unique(sub_obj$Disease))) next
  deg <- FindMarkers(sub_obj, ident.1 = "IgAN", ident.2 = "Norm", group.by = "Disease", test.use = "wilcox", features = protein$gene, only.pos = FALSE, logfc.threshold = 0, min.pct = 0.1, verbose = FALSE)
  if (nrow(deg) == 0) next
  deg$gene <- rownames(deg)
  avg_exp <- AverageExpression(sub_obj, features = deg$gene, group.by = "Disease", slot = "data")$RNA
  avg_exp_df <- as.data.frame(avg_exp)
  avg_exp_df$gene <- rownames(avg_exp_df)
  colnames(avg_exp_df)[colnames(avg_exp_df) == "IgAN"] <- "avg.exp_IgAN"
  colnames(avg_exp_df)[colnames(avg_exp_df) == "Norm"] <- "avg.exp_Norm"
  result <- deg %>% left_join(avg_exp_df, by = "gene") %>% inner_join(protein, by = "gene") %>% mutate(celltype = ct)
  safe_ct <- gsub("[[:space:]/\\+]", "_", ct)
  write.csv(result, paste0("protein_marker_", safe_ct, ".csv"), row.names = FALSE)
  all_results[[ct]] <- result
}

if (length(all_results) > 0) {
  combined <- bind_rows(all_results) %>% select(celltype, gene, avg_log2FC, avg.exp_IgAN, avg.exp_Norm, p_val, p_val_adj, pct.1, pct.2, everything())
  write.csv(combined, "all_celltypes_protein_markers_combined.csv", row.names = FALSE)
}

data <- read.csv("all_celltypes_protein_markers_combined.csv")
data <- filter(data, p_val < 0.05)
features <- unique(data$gene)
FeaturePlot(obj, features = features, ncol = 5)
data<-read.csv("all_celltypes_protein_markers_combined.csv")
data<-filter(data,data$p_val<0.05)
features<-data$gene
FeaturePlot(obj, features = features,ncol = 5)

library(CellChat)
#所有人群中-------
obj$celltype <- factor(obj$celltype)
cellchat <- createCellChat(object = obj, group.by = "celltype")
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat, do.fast = FALSE)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 5)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
dim(cellchat@net$count)
netVisual_bubble(cellchat,
  sources.use = "Macrophages",
  targets.use = levels(cellchat@idents),
  remove.isolate = FALSE) +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1))
netVisual_circle(
  cellchat@net$count,
  sources.use =levels(cellchat@idents),
  weight.scale = TRUE)

table(obj$celltype)
obj_sub <- subset(obj, celltype %in% c("Macrophages", "Enterocytes","Fibroblasts","Smooth muscle / Pericytes","Endothelial cells"))
obj_sub$celltype <- factor(obj_sub$celltype)
obj_sub$celltype <- droplevels(obj_sub$celltype)
cellchat <- createCellChat(object = obj_sub, group.by = "celltype")
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat, do.fast = FALSE)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 0)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
netVisual_circle(cellchat@net$count, 
                 vertex.weight = rowSums(cellchat@net$count), 
                 weight.scale = TRUE, 
                 label.edge = FALSE,
                 title.name = "Number of interactions")
p<-netVisual_bubble(cellchat, 
                 sources.use = c("Macrophages", "Enterocytes","Fibroblasts","Smooth muscle / Pericytes","Endothelial cells"),
                 targets.use = c("Macrophages"),
                 remove.isolate = FALSE,
                 title.name = "All communications") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1,size=12))+
  theme(axis.text.y = element_text(size=12))
p
ggsave(p,"ileum/cellchat.pdf",width = 6,height = 7)


#PBMC-----------------------------------------------------------------------------------------
set.seed(123)
obj <- subset(all_data, subset = Type_1 %in% c("PBMC_IgAN", "PBMC_Norm"))
obj$Disease <- ifelse(grepl("IgAN", obj$Type_1), "IgAN", "Norm")
Idents(obj) <- obj$Disease
table(Idents(obj))
DimPlot(obj, group.by = "Disease")
VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1)
FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + geom_smooth(method = "lm")
FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt")
obj <- subset(obj, 
              subset = nFeature_RNA > 400 &   
                nFeature_RNA < 4500 &     
                nCount_RNA > 800 &        
                nCount_RNA < 20000 &      
                percent.mt < 8 &         
                percent.HB < 0.5)        
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
obj <- ScaleData(obj, 
                 vars.to.regress = c("percent.mt", "percent.HB", "nCount_RNA"), 
                 verbose = FALSE)
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
ElbowPlot(obj, ndims = 50)
obj <- FindNeighbors(obj, dims = 1:30, k.param = 20)
obj <- FindClusters(obj, resolution = 0.6)   
sweep.res <- paramSweep(obj, PCs = 1:30, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
best.pK <- as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
nExp_poi <- round(0.06 * nrow(obj@meta.data))         
homotypic.prop <- modelHomotypic(obj$seurat_clusters)
nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
library(scDblFinder)
sce <- as.SingleCellExperiment(obj)
sce <- scDblFinder(sce)
meta <- data.frame(
  doublet_class = sce$scDblFinder.class,
  doublet_score = sce$scDblFinder.score,
  row.names = colnames(sce))
obj <- AddMetaData(obj, metadata = meta)
table(obj$doublet_class)
obj <- subset(obj, subset = doublet_class == "singlet")
obj <- RunUMAP(obj, dims = 1:30, min.dist = 0.3, spread = 1)
obj <- FindNeighbors(obj, dims = 1:30, k.param = 20)   
obj <- FindClusters(obj, resolution = 0.6)             
obj <- RunUMAP(obj, 
               dims = 1:30, 
               n.neighbors = 20,      
              min.dist = 0.5,       
              spread = 1.1,          
               metric = "euclidean") 
DimPlot(obj, reduction = "umap", label = TRUE, label.size =5, repel = TRUE)
markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
write.csv(markers,"markers_PBMC.csv")
top10 <- markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))
write.csv(top10, "top10_markers_per_cluster_PBMC.csv", row.names = FALSE)
print(top10, n = Inf)
DoHeatmap(obj, features = top10$gene) + NoLegend()
obj$celltype <- as.character(obj$seurat_clusters)
obj$celltype[obj$celltype %in% c("0","3","8")] <- "CD4+ T cells"
obj$celltype[obj$celltype %in% c("6")]                   <- "CD8+ T cells"
obj$celltype[obj$celltype %in% c("13")]                   <- "Monocytes"
obj$celltype[obj$celltype %in% c("2")]                   <- "NK cells"
obj$celltype[obj$celltype %in% c("1","5","7","10","12")] <- "B cells"
obj$celltype[obj$celltype %in% c("11")]                  <- "Plasmablasts"
obj$celltype[obj$celltype %in% c("4","9")]                   <- "Monocytes"
obj$celltype[obj$celltype %in% c("14","15")]             <- "Dendritic cells"
obj$celltype[obj$celltype %in% c("16")]                  <- "Proliferating cells"
obj$celltype[obj$celltype %in% c("17")]                  <- "Unclassified"
Idents(obj) <- "celltype"
DimPlot(obj, group.by = "celltype", label = TRUE, repel = TRUE, 
        label.size = 5, raster = FALSE)+
  theme(axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size = 18)) 
saveRDS(obj, file = "IgAN_PBMC_obj.rds")
obj <- readRDS("/Users/heyu/Desktop/单细胞测序/igan/IgAN_PBMC_obj.rds")
top <- markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC) %>%        
  arrange(cluster, desc(avg_log2FC)) %>%
  pull(gene) %>%
  unique()
DotPlot(obj, 
        features = markers_to_plot, 
        group.by = "celltype",     
        cols = c("lightgrey", "#FF4B4B"), 
        dot.scale = 4) +                  
  coord_flip() +                          
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 16),
        axis.text.y = element_text(size = 16)) 

markers_to_plot <- c(
  "MS4A1", "CD79A",                 # B cells
  "LEF1", "TCF7",          # CD4+ T 
  "CD8B", "NELL2",             # CD8+ T
  "CD3D", "CD3E","IL7R",
  "CLEC4C", "LILRA4", "CD1C",       # DC (pDC + cDC)
  "CD14", "LYZ", "S100A9",          # Monocytes / Macrophages
  "GNLY", "GZMH", "FGFBP2",         # NK 
  "JCHAIN", "IGHA1",                # Plasmablasts / Plasma
  "MKI67", "PCLAF", "TYMS"        # Proliferating cells
)
obj_sub <- subset(obj, 
                  idents = c("Monocytes", "CD4+ T cells", "CD8+ T cells", 
                             "NK cells", "B cells","Plasmablasts"))
DotPlot(obj_sub, 
        features = c("RETN","S100A9","S100A8","RNASE6","AHNAK","CFD","SULF2",
                     "TGFBR2"), 
        group.by = "celltype",     
        cols = c("lightgrey", "#FF4B4B"), 
        dot.scale = 6) +                  
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.y = element_text(size = 12)) 


protein<-read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/tissue expression/ARCHS4_Tissues_table.xlsx")
features<-as.character(protein$gene)
setwd("/Users/heyu/Desktop/单细胞测序/igan/PBMC/")
cell_types <- c(
  "B cells", "CD4+ T cells", "CD8+ T cells", "Dendritic cells",
  "Monocytes", "NK cells", "Plasmablasts", "Proliferating cells")
Idents(obj) <- "celltype"
all_results <- list()
for (ct in cell_types) {
  if (!ct %in% levels(Idents(obj))) {
    message("Cell type not found, skipped: ", ct)
    next
  }
  sub_obj <- subset(obj, idents = ct)
  if (!all(c("IgAN", "Norm") %in% unique(sub_obj$Disease))) {
    message("Missing control group, skipped: ", ct)
    next
  }
  deg <- FindMarkers(object = sub_obj, ident.1 = "IgAN", ident.2 = "Norm", group.by = "Disease", test.use = "wilcox", features = protein$gene, only.pos = FALSE, logfc.threshold = 0, min.pct = 0.1, verbose = FALSE)
  if (nrow(deg) == 0) {
    message("No significant proteins: ", ct)
    next
  }
  deg$gene <- rownames(deg)
  avg_exp <- AverageExpression(object = sub_obj, features = deg$gene, group.by = "Disease", slot = "data")$RNA
  avg_exp_df <- as.data.frame(avg_exp)
  avg_exp_df$gene <- rownames(avg_exp_df)
  colnames(avg_exp_df)[colnames(avg_exp_df) == "IgAN"] <- "avg.exp_IgAN"
  colnames(avg_exp_df)[colnames(avg_exp_df) == "Norm"] <- "avg.exp_NM"
  result <- deg %>% left_join(avg_exp_df, by = "gene") %>% inner_join(protein, by = "gene") %>% mutate(celltype = ct)
  safe_ct <- gsub("[[:space:]/\\+]", "_", ct)
  write.csv(result, paste0("protein_marker_", safe_ct, "_new.csv"), row.names = FALSE)
  all_results[[ct]] <- result
  message("Done: ", ct, ", found ", nrow(result), " proteins")
}
if (length(all_results) > 0) {
  combined <- bind_rows(all_results) %>% select(celltype, gene, avg_log2FC, avg.exp_IgAN, avg.exp_NM, p_val, p_val_adj, pct.1, pct.2, everything())
  write.csv(combined, "all_celltypes_protein_markers_combined_new.csv", row.names = FALSE)
  message("\nAll done! Combined ", nrow(combined), " records")
  message("Saved: all_celltypes_protein_markers_combined_new.csv")
} else {
  message("\nNo results to combine. Please check:")
  message("1. Are these cell types present in Idents(obj)?")
  message("2. Does each cell type contain both IgAN and Norm samples?")
  message("3. Do protein$gene match the gene names in the Seurat object?")
}
FeaturePlot(obj, features = c("RETN","S100A9","S100A8","RNASE6","AHNAK","CFD","SULF2",
                              "TGFBR2"),ncol = 4)
FeaturePlot(obj, features = c("RETN","S100A9","S100A8","RNASE6","AHNAK","CFD","SULF2",
                              "TGFBR2"),ncol = 2)




#kidney-----------------------------------------------------------------
set.seed(123)
setwd("/Users/heyu/Desktop/单细胞测序/IgA_web_data")
obj<-CreateSeuratObject(read.csv("project_IgA_nephropathy_counts.csv",header = T,row.names = 1))
colnames(obj@meta.data)
table(obj$orig.ident)
obj <- subset(obj, subset = orig.ident %in% c("IgAN", "NM"))
obj$group<-ifelse(obj$orig.ident=="IgAN","IgAN","NM")
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
obj[["percent.HB"]] <- PercentageFeatureSet(obj, pattern = "^HB[AB]")   
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") 
cat("总细胞数：", ncol(obj), "\n")
cat("IgAN 细胞数：", sum(obj$orig.ident == "IgAN"), "\n")
cat("NM 细胞数：", sum(obj$orig.ident == "NM"), "\n\n")
FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", 
               group.by = "group")
obj <- subset(obj,
  subset = nFeature_RNA > 200 & 
    nFeature_RNA < 7000 & 
    nCount_RNA > 500 & 
    nCount_RNA < 100000 & 
    percent.mt < 15 & 
    percent.HB < 1)
DefaultAssay(obj) <-"RNA"
obj<-NormalizeData(obj)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
obj <- ScaleData(obj, 
                 vars.to.regress = c("percent.mt", "percent.HB", "nCount_RNA"), 
                 verbose = FALSE)
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
ElbowPlot(obj, ndims = 50)
obj <- FindNeighbors(obj, dims = 1:30, k.param = 15)
obj <- FindClusters(obj, resolution = 2.5)       
obj <- RunUMAP(obj, dims = 1:30, 
               n.neighbors = 30, 
               min.dist = 0.6,      
               spread = 1.3)
DimPlot(obj, reduction = "umap", label = TRUE, label.size =5, repel = TRUE)
obj$celltype <- as.character(obj$seurat_clusters)
DotPlot(obj, 
        features = c(
          "CUBN", "PDZK1", "SLC5A12", "SLC13A2",     # Proximal tubule cell
          "SLC12A1",                                  # Loop of Henle
          "AQP2", "AQP3",                             # Principal cell
          "AQP6",                                     # Intercalated cells
          "WT1", "NPHS2", "PCOLCE2",                  # Podocyte
          "PDGFRB","AKAP12","COL1A1", "COL1A2","LUM", "ACTN1",# Mesangial cell
          "CDH5", "KDR", "FLT1", "PLVAP",             # Endothelial cell
          "CD68", "CD14", "ITGAM",                    # Macrophage
          "CD3D", "CD3E"),  # T cell
        group.by = "celltype",     
        cols = c("lightgrey", "#FF4B4B"), 
        dot.scale = 4) +                  
  coord_flip() +                          
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        axis.text.y = element_text(size = 9)) 
markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
top10 <- markers %>%
  group_by(celltype) %>%
  top_n(n = 10, wt = avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))
write.csv(markers, "markers_per_cluster_kidney.csv", row.names = FALSE)
DoHeatmap(obj, features = top10$gene) + NoLegend()
obj$celltype <- as.character(obj$seurat_clusters)
obj$celltype <- dplyr::recode(obj$celltype,
                                     "0"  = "Proximal tubule cells",
                                     "1"  = "Proximal tubule cells",
                                     "10"  = "Macrophages",
                                     "11" = "Macrophages",
                                     "12" = "Endothelial cells",
                                     "13"  = "Proximal tubule cells",
                                     "14"  = "Proximal tubule cells",
                                     "15"  = "T cells",
                                     "16"  = "Proximal tubule cells",
                              "17"  = "Principal cells",
                              "18"  = "Proximal tubule cells",
                              "19"  = "Intercalated cells",
                              "2"  = "Proximal tubule cells",
                              "20"  = "Proximal tubule cells",
                              "21"  = "Proximal tubule cells",
                              "22"  = "Podocytes",
                              "23"  = "Loop of Henle",
                              "24"  = "Principal cells",
                              "25"  = "Principal cells",
                              "26"  = "Principal cells",
                              "27"  = "Intercalated cells",
                              "28"  = "Proximal tubule cells",
                              "29"  = "Macrophages",
                              "3"  = "T cells",
                              "30"  = "Proximal tubule cells",
                                     "4"  = "Proximal tubule cells",
                                     "5"  = "Mesangial cells",
                                     "6"  = "Proximal tubule cells",
                                     "7"  = "Proximal tubule cells",
                                     "8" = "Proximal tubule cells",
                                     "9" = "Proximal tubule cells")
DotPlot(obj, 
        features = c(
          "CUBN", "PDZK1", "SLC5A12", "SLC13A2",     # Proximal tubule cell
          "SLC12A1",                                  # Loop of Henle
          "AQP2", "AQP3",                             # Principal cell
          "AQP6",                                     # Intercalated cells
          "WT1", "NPHS2", "PCOLCE2",                  # Podocyte
          "PDGFRB","AKAP12","COL1A1", "COL1A2","LUM", "ACTN1",# Mesangial cell
          "CDH5", "KDR", "FLT1", "PLVAP",             # Endothelial cell
          "CD68", "CD14", "ITGAM",                    # Macrophage
          "CD3D", "CD3E"),  # T cell
        group.by = "celltype",     
        cols = c("lightgrey", "#FF4B4B"), 
        dot.scale = 4) +                  
  coord_flip() +                          
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        axis.text.y = element_text(size = 9)) 
table(obj$celltype)
DimPlot(obj, group.by = "celltype", label = TRUE, repel = TRUE,
        label.size = 5, raster = FALSE, pt.size = 1.8)
DoHeatmap(obj, features = top10$gene) + NoLegend()

Idents(obj) <- obj$celltype
markers <- FindAllMarkers(obj, 
                          only.pos = TRUE, 
                          min.pct = 0.25, 
                          logfc.threshold = 0.25)

urine<- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/urine/no_depletion/normalized_no depletion.xlsx")
urine$FDR<-as.numeric(urine$FDR)
urine<-filter(urine,urine$FDR<0.05&urine$FC>0)
urine_protein<- as.character(urine$Genes) #256个
urine_protein_in_obj <- urine_protein[urine_protein %in% rownames(obj)] #175
write.csv(urine_protein_in_obj,"unrine_needmap.csv")

obj$celltype <- factor(obj$celltype)
protein <- read.csv("unrine_needmap.csv")

cell_types <- c(
  "Endothelial cells", "Intercalated cells", "Loop of Henle",
  "Macrophages", "Mesangial cells", "Podocytes",
  "Principal cells", "Proximal tubule cells", "T cells")

all_results <- list()
for (ct in cell_types) {
  if (!ct %in% levels(obj$celltype)) {
    message("Cell type not found, skipped: ", ct)
    next
  }
  sub_obj <- subset(obj, celltype == ct)
  if (!all(c("IgAN", "NM") %in% unique(sub_obj$group))) {
    message("Missing control group, skipped: ", ct)
    next
  }
  deg <- FindMarkers(object = sub_obj, ident.1 = "IgAN", ident.2 = "NM", group.by = "group", test.use = "wilcox", features = protein$gene, only.pos = FALSE, verbose = FALSE)
  if (nrow(deg) == 0) {
    message("No significant proteins: ", ct)
    next
  }
  deg$gene <- rownames(deg)
  avg_exp <- AverageExpression(object = sub_obj, features = deg$gene, group.by = "group", slot = "data")$RNA
  avg_exp_df <- as.data.frame(avg_exp)
  avg_exp_df$gene <- rownames(avg_exp_df)
  colnames(avg_exp_df)[colnames(avg_exp_df) == "IgAN"] <- "avg.exp_IgAN"
  colnames(avg_exp_df)[colnames(avg_exp_df) == "NM"] <- "avg.exp_NM"
  result <- deg %>% left_join(avg_exp_df, by = "gene") %>% inner_join(protein, by = "gene") %>% mutate(celltype = ct)
  safe_ct <- gsub("[[:space:]/\\+]", "_", ct)
  write.csv(result, paste0("protein_marker_", safe_ct, ".csv"), row.names = FALSE)
  all_results[[ct]] <- result
  message("Done: ", ct, ", found ", nrow(result), " proteins")
}
if (length(all_results) > 0) {
  combined <- bind_rows(all_results) %>% select(celltype, gene, avg_log2FC, avg.exp_IgAN, avg.exp_NM, p_val, p_val_adj, pct.1, pct.2, everything())
  write.csv(combined, "all_celltypes_protein_markers_combined.csv", row.names = FALSE)
  message("\nAll done! Combined ", nrow(combined), " records")
} else {
  message("\nNo results to combine.")
}


library(tidyverse)
library(ggplot2)
library(ggsci)  
library(ggh4x)
library(patchwork)
df <- read.csv("all_celltypes_protein_markers_combined.csv")
df1<-filter(df,df$avg_log2FC>0&df$p_val<0.05)
plot_data <- df %>%
  mutate(
    pct_IgAN = pct.1,
    pct_NM   = pct.2
  ) %>%
  select(celltype, gene, avg_log2FC,
         avg.exp_IgAN, avg.exp_NM,
         pct_IgAN, pct_NM,p_val) %>%
  pivot_longer(
    cols = c(avg.exp_IgAN, avg.exp_NM, pct_IgAN, pct_NM),
    names_to = c(".value", "group"),
    names_sep = "_"
  ) %>%
  mutate(group = factor(group, levels = c("NM", "IgAN")))
complete_grid <- expand.grid(
  celltype = unique(plot_data$celltype),
  gene     = unique(plot_data$gene),
  group    = c("NM", "IgAN"),
  stringsAsFactors = FALSE
)

plot_data_full <- complete_grid %>%
  left_join(plot_data, by = c("celltype", "gene", "group")) %>%
  mutate(
    avg.exp = replace_na(avg.exp, 0),
    pct     = replace_na(pct, 0))
plot_data_full<-filter(plot_data_full,plot_data_full$gene %in% df1$gene)
ggplot(plot_data_full, aes(x = group, y = gene)) +
  geom_point(aes(size = pct, color = avg.exp), alpha = 0.9) +
  scale_color_gradient2(
    low = "white",
    mid = "white",
    high = "#AA332C",
    midpoint =0,
    limits = c(0, 5),
    oob = scales::squish,
    name = "avg.exp"
  ) +
  scale_size_continuous(range = c(0,10), name = "pct.exp") +
  facet_wrap(~ celltype, nrow = 1, scales = "free_x", strip.position = "top") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 9),
    strip.background = element_blank(),
    strip.text = element_text(angle = 90, hjust = 0, size = 9),
    panel.grid = element_blank(),
    legend.position = "right"
  ) +
  labs(x = NULL, y = NULL)



df <- read.csv("all_celltypes_protein_markers_combined.csv")
df1 <- df %>% filter(avg_log2FC > 0 & p_val < 0.05)
plot_data <- df %>%
  mutate(
    is_significant = (avg_log2FC > 0 & p_val < 0.05),   
    pct_IgAN = pct.1,
    pct_NM = pct.2
  ) %>%
  select(celltype, gene, avg_log2FC,
         avg.exp_IgAN, avg.exp_NM,
         pct_IgAN, pct_NM, p_val, is_significant)
plot_data_long <- plot_data %>%
  pivot_longer(
    cols = c(avg.exp_IgAN, avg.exp_NM, pct_IgAN, pct_NM),
    names_to = c(".value", "group"),
    names_sep = "_"
  ) %>%
  mutate(group = factor(group, levels = c("NM", "IgAN")))
complete_grid <- expand.grid(
  celltype = unique(plot_data_long$celltype),
  gene = unique(plot_data_long$gene),
  group = c("NM", "IgAN"),
  stringsAsFactors = FALSE
)

plot_data_full <- complete_grid %>%
  left_join(plot_data_long, by = c("celltype", "gene", "group")) %>%
  mutate(
    avg.exp = replace_na(avg.exp, 0),
    pct = replace_na(pct, 0),
    is_significant = replace_na(is_significant, FALSE)
  ) %>%
  filter(gene %in% df1$gene)
ggplot(plot_data_full, aes(x = group, y = gene)) +
  geom_point(aes(size = pct, color = avg.exp), alpha = 0.85) +
  geom_point(data = filter(plot_data_full, is_significant),
             aes(size = pct * 1.08), 
             shape = 1, color = "black", stroke = 0.3, linetype = "dashed") +
  
  scale_color_gradient2(
    low = "white", mid = "white", high = "#AA332C",
    midpoint = 0, limits = c(0, 5), oob = scales::squish,
    name = "avg.exp"
  ) +
  scale_size_continuous(range = c(0, 6), name = "pct.exp") +
  
  facet_wrap(~ celltype, nrow = 1, scales = "free_x", strip.position = "top") +
  
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 9),
    strip.background = element_blank(),
    strip.text = element_text(angle = 90, hjust = 0, size = 9),
    panel.grid = element_blank(),
    legend.position = "right"
  ) 


df1<-read_excel("regulated_markers.xlsx")
table(df1$cells)
df1<-filter(df1,df1$cells=="Proximal tubule cells")
obj_sub <- ScaleData(obj, features =df1$gene)
DoHeatmap(obj_sub, 
          features = df1$gene, 
          group.by = "celltype",     
          size = 2.3) 
marker<-c("TGFBI","AKAP9","C5","NRN1","BMP1","ADD3","AVP","FARP1","PCLO")
FeaturePlot(obj, features = marker)
top <- markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC) %>%        
  arrange(cluster, desc(avg_log2FC)) %>%
  pull(gene) %>%
  unique()
DotPlot(obj, 
        features = c(
          "CUBN", "PDZK1", "SLC5A12", "SLC13A2",     # Proximal tubule cell
          "SLC12A1",                                  # Loop of Henle
          "AQP2", "AQP3",                             # Principal cell
          "AQP6",                                     # Intercalated cells
          "WT1", "NPHS2", "PCOLCE2",                  # Podocyte
          "COL1A1", "LUM", "PDGFRB","PDGFRA", "COL1A2", "AKAP12", "ACTN1",# Mesangial cell
          "CDH5", "KDR", "FLT1", "PLVAP",             # Endothelial cell
          "CD68", "CD14", "ITGAM",                    # Macrophage
          "CD3D", "CD3E"),  # T cell
        group.by = "celltype",     
        cols = c("lightgrey", "#FF4B4B"), 
        dot.scale = 4) +                  
  coord_flip() +                          
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        axis.text.y = element_text(size = 9)) 
FeaturePlot(obj, features = c("CD68"))
FeaturePlot(obj, features = c("COL1A1", "LUM", "PDGFRB", "COL1A2", "AKAP12", "ACTN1"))


#尿液Marker--
data <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/urine/no_depletion/normalized_no depletion.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05)
colnames(data1)
data1<-filter(data1,data1$FC>0)
gene_list <- as.character(data1$Genes)

valid_genes <- gene_list[gene_list %in% rownames(obj)]
starts <- seq(1, length(valid_genes), by = 16)
for (j in seq_along(starts)) {
  start_idx <- starts[j]
  end_idx   <- min(start_idx + 15, length(valid_genes))   
  genes_this_group <- valid_genes[start_idx:end_idx]
  p <- FeaturePlot(
    obj, 
    features = genes_this_group) 
  ggsave(
    filename = sprintf("FeaturePlot_Group%02d.pdf", j),
    plot = p,
    width = 13,
    height = 11,
    units = "in",
    dpi = 300)}

Idents(obj) <- "celltype"
mac <- subset(obj, idents = "Macrophages")
genes_of_interest <- c(c("ABCA1","AKAP9","APOC1","C1QB","C3",
                         "DPEP2","EFTUD2","F13A1","FCGRT","FNBP1",
                         "FTH1","FTL","MCMBP","RCSD1","SERPINA1",
                         "SNCA","SRGN","TGFBI","USP15"))
expr_data <- FetchData(object = mac, vars = genes_of_interest)
disease_info <- mac@meta.data[, "group", drop = FALSE]
violin_data <- cbind(disease_info, expr_data)
write.csv(violin_data,"violin_data_mac.csv")

Idents(obj) <- "celltype"
podo <- subset(obj, idents = "Podocytes")
genes_of_interest <- c("BMP1")
expr_data <- FetchData(object = podo , vars = genes_of_interest)
disease_info <- podo @meta.data[, "group", drop = FALSE]
violin_data <- cbind(disease_info, expr_data)
write.csv(violin_data,"violin_data_podo.csv")

df1<-read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/marker_selection/proteinlist.xlsx")
p<-FeaturePlot(obj, features = df1$urine,ncol = 5)
df1$urine
ggsave(p,filename="maker28.pdf",width = 16,height = 16)

