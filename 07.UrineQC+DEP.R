rm(list = ls())
#install.packages("umap") 
#install.packages("uwot")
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

setwd("D:/Case-control proteomics/urine/")
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/urine/no_depletion")
df<-read_excel("20260302_124045_Urine-IgA-zhangyuemiao_Report-发送.xlsx")
sample_cols <- colnames(df)[-1] 
hc_cols   <- sample_cols[grepl("HC", sample_cols, ignore.case = TRUE)]
igan_cols <- sample_cols[grepl("IgA", sample_cols, ignore.case = TRUE)]
cat("HC 样本数:", length(hc_cols), "\n")
cat("IgAN 样本数:", length(igan_cols), "\n")
identified <- df %>%
  mutate(
    Protein = .[[1]],                        
    in_HC   = rowSums(select(., all_of(hc_cols)) > 0, na.rm = TRUE) > 0,
    in_IgAN = rowSums(select(., all_of(igan_cols)) > 0, na.rm = TRUE) > 0
  ) %>%
  select(Protein, in_HC, in_IgAN)
set_HC   <- identified %>% filter(in_HC)   %>% pull(Protein)
set_IgAN <- identified %>% filter(in_IgAN) %>% pull(Protein)
cat("HC 鉴定蛋白数:  ", length(set_HC), "\n")
cat("IgAN 鉴定蛋白数:", length(set_IgAN), "\n")
cat("交集蛋白数:     ", length(intersect(set_HC, set_IgAN)), "\n")



data[data == 0] <- NA
non_na_count_per_protein <- colSums(!is.na(data))
protein_cols <- 5:ncol(data)                        
non_na_count_per_protein <- colSums(!is.na(data[, protein_cols]))
result <- data.frame(
  Protein              = names(non_na_count_per_protein),
  Detected_in_Samples  = non_na_count_per_protein)
result
write.csv(result,"identified.csv")
data<-read_excel("including_cre.xlsx")
data1 <- data %>%
  mutate(across(-c(1 ), ~ as.numeric(.))) %>%
  mutate(across(-c(1), ~ . / `Creatinine mg/dl`))
write.csv(data1,"adjusted_creatinine.csv")

data1$Group <- c(rep("HC", 50), rep("IgAN", 100))
result <- data1 %>%
  group_by(Group) %>%
  summarise(across(everything(), mean, na.rm = TRUE))
write.csv(result,"abundance.csv")
str(result)
library(dplyr)
protein_names <- names(result)[-1]

top5_result <- result %>%
  rowwise() %>%
  mutate(
    vals = list(as.numeric(c_across(all_of(protein_names)))),
    idx = list(order(unlist(vals), decreasing = TRUE)[1:5]),
    top5_proteins = paste(protein_names[unlist(idx)], collapse = ", "),
    top5_values = paste(round(unlist(vals)[unlist(idx)],2), collapse = ", "),
    top5_sum = sum(unlist(vals)[unlist(idx)]),
    total_abundance = sum(unlist(vals)),
    top5_percent = top5_sum / total_abundance * 100
  ) %>%
  select(Group, top5_proteins, top5_values, top5_sum, total_abundance, top5_percent) %>%
  ungroup()
top5_result
write.csv(top5_result,"top5_protein_abundance.csv")


# PCA--------------------------------------------------------
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/urine/no_depletion/")
setwd("D:/Case-control proteomics/urine/no_depletion/")
data <- read_excel("normalized_no depletion.xlsx")
data <- data[, 2:151]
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
  labs(
    x = paste0("PC1 (", var_exp[1], "%)"),
    y = paste0("PC2 (", var_exp[2], "%)")) +
  scale_color_manual(
    values = c(
      "IgAN" = "#2E58A4",
      "HC" = "#B69D71")) +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text = element_text(size = 20))
p
ggsave(p,file="PCA_nodepletion.tiff",width = 6,height = 5)
ggsave(p,file="PCA_nodepletion.pdf",width = 6,height = 5)

setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/urine/no_depletion/")
setwd("D:/Case-control proteomics/urine/no_depletion/")
data <- read_excel("normalized_no depletion.xlsx")
data$FDR <- p.adjust(data$p, method = "fdr")
write.csv(data,"DEP_fdr.csv")
data <- read_excel("normalized_no depletion.xlsx")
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
  scale_x_continuous(limits = c(-36, 33)) +  
  scale_y_continuous(limits = c(0, 111))+
  geom_label_repel(data = subset(data, data$FDR < 0.05),
                   aes(FC, log10Pvalue, label = Genes),
                   size = 7,
                   max.overlaps = 15)+
  theme(
    panel.background = element_blank(),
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

#enrichment---------------------------------------------------------------------------
data <- read_excel("normalized_no depletion.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05&data$FC>0)#256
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
write.csv(GO,"GO_high.csv")
options(timeout = 1200)  
install.packages("R.utils", quiet = TRUE)
library(R.utils)
R.utils::setOption("clusterProfiler.download.method", "curl")
getOption("clusterProfiler.download.method")   
options("timeout")                            
library(clusterProfiler)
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
    multiVals = "first"   )
  paste(symbols, collapse = "/")
}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_high.csv")

enrich<-read.csv("enrichment.csv")
list1<-as.list(enrich$Description)
list1 <- rev(list1)
enrich$Description<-factor(enrich$Description,levels = list1)
enrich$p<--log10(enrich$p.adjust)
summary(enrich$p)
enrich$GeneRatio <- as.numeric(sub("(\\d+)/(\\d+)", "\\1", enrich$GeneRatio)) / 
  as.numeric(sub("(\\d+)/(\\d+)", "\\2", enrich$GeneRatio))
summary(enrich$p)
str(enrich)
p<-ggplot(enrich, aes(y = Description,x = p))+
  geom_point(aes(size = Count, color = GeneRatio)) +  
  scale_color_gradient(low = "blue", high = "red") +  
  labs(x = expression(-log[10]~FDR))+
  theme_bw(base_size = 30) 
p
ggsave(p,filename="KEGG.tiff",width = 14,height = 12)
ggsave(p,filename="KEGG.pdf",width = 14,height = 12)



kegg1<-read_excel("GO_figure.xlsx")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(
    p_label = sprintf("%.1e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
kegg1<-filter(kegg1,kegg1$Sub=="KEGG")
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
ggsave(p1,filename="KEGG_enrich.pdf",width = 8,height = 3)

kegg1<-read_excel("GO_figure.xlsx")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(
    p_label = sprintf("%.1e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
kegg1<-filter(kegg1,kegg1$Sub=="GOBP")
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
ggsave(p1,filename="GOBP_enrich.pdf",width = 8,height =4)
