rm(list = ls())
library(uwot)
library(umap)
library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(ggplot2)
library(reshape2)
library(pheatmap)
library(ggplot2)
library(reshape2)
library(dplyr)
library(org.Hs.eg.db)
library(clusterProfiler)
library(DOSE)
library(limma)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(readxl)
library(stats)
library(VennDiagram)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/")
#PCA--------------------------------------------------------
data <- read_excel("normalized.xlsx")
data <- data[, 6:155]
data_t <- t(data)
rownames(data_t)
group <- ifelse(grepl("IgA", rownames(data_t)), "IgAN",
                ifelse(grepl("HC", rownames(data_t)), "HC", NA))
group <- factor(group, levels = c("IgAN", "HC"))
data_t <- data_t[, apply(data_t, 2, var, na.rm = TRUE) != 0]
pca <- prcomp(data_t, scale. = FALSE)
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Group = group)
var_exp <- round(summary(pca)$importance[2, 1:2] * 100, 2)
p <- ggplot(pca_df, aes(PC1, PC2, color = Group)) +
  geom_point(size = 3, alpha = 1) +
  labs(x = paste0("PC1 (", var_exp[1], "%)"),
    y = paste0("PC2 (", var_exp[2], "%)")) +
  scale_color_manual(
    values = c(
      "IgAN" = "#2E58A4",
      "HC" = "#B69D71")) +
  theme_classic() +
  theme(axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text = element_text(size = 20))
p
ggsave(p,file="PCA.tiff",width = 6,height = 5)
ggsave(p,file="PCA.pdf",width = 6,height = 5)

#DEP analysis----------------------------------------------------------------
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data$Sig <- "no"
data$Sig[data$FDR<0.05&data$FC>0] <- "Up"
data$Sig[data$FDR<0.05&data$FC<0] <- "Down"
table(data$Sig)
summary(data$FC)
summary(data$FDR)
data$log10Pvalue<--log10(data$FDR)
summary(data$log10Pvalue)
p1 <- ggplot(data, aes(x = FC, y = log10Pvalue, colour = Sig)) + 
  geom_point(alpha = 1, size =4) +  
  scale_color_manual(values = c("#104f8d", "#d2dae2", "#b04f48"),
                     labels = c("down", "no", "up")) +
  geom_vline(xintercept = 0, lty = 3, col = "black", lwd = 0.8) +  
  geom_hline(yintercept = -log10(0.05), lty = 4, col = "black", lwd = 0.8) +
  labs(
    y = expression(-log[10]~FDR),
    x = expression(log[2]~FC~(IgAN~vs~HC)))+
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none",
        legend.title = element_blank()) + 
  scale_x_continuous(limits = c(-41, 35)) +  
  scale_y_continuous(limits = c(0, 111))+
  geom_label_repel(data = subset(data, data$FDR < 0.05),
                   aes(FC, log10Pvalue, label = Genes),
                   size = 7,
                   max.overlaps = 28)+
  theme(panel.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text = element_text(size = 20, colour = "black"))
p1  
ggsave(p1, filename = "volcano.tiff", width =8, height = 10, dpi = 300)
ggsave(p1, filename = "volcano.pdf", width =8, height = 10, dpi = 300)


#富集--------------------------------------------------------------------------
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05) #623
gene_list<-data1$Genes
enrich_go <- enrichGO(
  gene = gene_list,              
  OrgDb = org.Hs.eg.db,           
  keyType = "SYMBOL",            
  ont = "ALL",                    
  pAdjustMethod = "fdr",          
  pvalueCutoff = 0.05,            
  qvalueCutoff = 0.2,             
  readable = TRUE)
GO<-enrich_go@result
write.csv(GO,"GO.csv")
gene_symbol <- gene_list
entrez_ids <- mapIds(
  x = org.Hs.eg.db,       
  keys = gene_symbol,      
  column = "ENTREZID",     
  keytype = "SYMBOL",      
  multiVals = "first")    
entrez_ids <- entrez_ids[!is.na(entrez_ids)]
enrich_kegg <- enrichKEGG(
  gene = entrez_ids,       
  organism = "hsa",        
  keyType = "kegg",       
  pvalueCutoff = 0.05,     
  pAdjustMethod = "fdr",   
  qvalueCutoff = 0.2)
KEGG<-enrich_kegg@result
entrez_to_symbol <- function(entrez_ids) {
  ids <- unlist(strsplit(entrez_ids, split = "/"))
  symbols <- mapIds(
    org.Hs.eg.db,
    keys = ids,
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"  )
  paste(symbols, collapse = "/")}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG.csv")


kegg1<-read.csv("KEGG_figure.csv")
kegg1$p <- -log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.2e", p.adjust))
kegg1$Description <- factor(kegg1$Description, 
                            levels = kegg1$Description[order(kegg1$p)])
p1 <- ggplot(kegg1, aes(x = p, y = Description, fill = Count)) +
  geom_bar(stat = "identity", 
           width = 0.75, 
           color = "white", 
           linewidth = 0.4) +
  scale_fill_gradient(low = "#FFEDD5", high = "#D73027", 
                      name = "Gene\nCount") +
  geom_text(aes(label = p_label), 
            x = max(kegg1$p) * 1.08, 
            hjust = 0, 
            vjust = 0.5, 
            size = 5.5,
            color = "black") +
  labs(title = "KEGG Enrichment",
       x = expression(-log[10](FDR)),
       y = "") +
  theme_classic(base_size = 16) +
  theme(
    axis.text.y = element_text(size = 13.5),
    axis.text.x = element_text(size = 13),
    plot.title = element_text(hjust = 0.5, size = 18),
    legend.position = "right",
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 11),
    legend.key.height = unit(1.2, "cm"), 
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.5))
print(p1)
ggsave(p1,filename="KEGG.pdf",width = 8,height = 4)
kegg1<-read.csv("GO_figure.csv")
kegg1$p <- -log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.2e", p.adjust))
kegg1$Description <- factor(kegg1$Description, 
                            levels = kegg1$Description[order(kegg1$p)])
p1 <- ggplot(kegg1, aes(x = p, y = Description, fill = Count)) +
  geom_bar(stat = "identity", 
           width = 0.75, 
           color = "white", 
           linewidth = 0.4) +
  scale_fill_gradient(low = "#FFEDD5", high = "#D73027", 
                      name = "Gene\nCount") +
  geom_text(aes(label = p_label), 
            x = max(kegg1$p) * 1.08, 
            hjust = 0, 
            vjust = 0.5, 
            size = 5.5,
            color = "black") +
  labs(title = "GOBP Enrichment",
       x = expression(-log[10](FDR)),
       y = "") +
  theme_classic(base_size = 16) +
  theme(
    axis.text.y = element_text(size = 13.5),
    axis.text.x = element_text(size = 13),
    plot.title = element_text(hjust = 0.5, size = 18),
    legend.position = "right",
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 11),
    legend.key.height = unit(1.2, "cm"), 
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.5))
print(p1)
ggsave(p1,filename="GOBP.pdf",width = 8,height = 4)
