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
library(BiocManager)
library(MEGENA)
library(WGCNA)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
data_df<-read_excel("MEGENA.xlsx")
colnames(data_df)
category_cols <- c("M", "E", "S", "T", "C")  
continuous_cols <- c("Proteinuria", "Hemauria","eGFR",
                     "Creatinine","IgA" ) 
library(reshape2)
library(readxl)
library(reshape2)
library(ggplot2)
library(psych)
X <- data_df[, 12:1844]
data_df$M<-as.numeric(data_df$M)
data_df$E<-as.numeric(data_df$E)
data_df$S<-as.numeric(data_df$S)
data_df$T<-as.numeric(data_df$T)
data_df$C<-as.numeric(data_df$C)
class(data_df$M)
Y1<-data_df[, c( "M", "E", "S", "T", "C")]  
Y2<-data_df[, c("Proteinuria", "Hemauria","eGFR",
                "Creatinine" ,"IgA")]
rownames(X) <- NULL
rownames(Y1) <- NULL
rownames(Y2) <- NULL
corr_res1 <- corr.test(as.matrix(X), as.matrix(Y1), method="spearman",use = "pairwise", adjust = "none")
corr_res2 <- corr.test(as.matrix(X), as.matrix(Y2), method="pearson",use = "pairwise", adjust = "none")
r_matrix1 <- corr_res1$r
r_matrix2 <- corr_res2$r
r_matrix<-cbind(r_matrix1,r_matrix2)
p_matrix1 <- corr_res1$p   
p_matrix2 <- corr_res2$p 
p_matrix<-cbind(p_matrix1,p_matrix2)
p_signif <- ifelse(p_matrix < 0.001, "***",
                   ifelse(p_matrix < 0.01, "**",
                          ifelse(p_matrix < 0.05, "*", "")))
r_long <- melt(r_matrix, varnames = c("X_var", "Y_var"), value.name = "r")
p_long <- melt(p_matrix, varnames = c("X_var", "Y_var"), value.name = "p")
p_sig <- melt(p_signif, varnames = c("X_var", "Y_var"), value.name = "p_signif")
plot_data <- cbind(r_long, p = p_long$p)
plot_data <- cbind(plot_data, p_signif = p_sig$p_signif)
write.csv(plot_data,"correlation.csv")
M_col<-filter(plot_data,plot_data$Y_var=="M"&plot_data$p<0.05)
E_col<-filter(plot_data,plot_data$Y_var=="E"&plot_data$p<0.05)
S_col<-filter(plot_data,plot_data$Y_var=="S"&plot_data$p<0.05)
T_col<-filter(plot_data,plot_data$Y_var=="T"&plot_data$p<0.05)
C_col<-filter(plot_data,plot_data$Y_var=="C"&plot_data$p<0.05)
Proteinuria_col<-filter(plot_data,plot_data$Y_var=="Proteinuria"&plot_data$p<0.05)
Hemauria_col<-filter(plot_data,plot_data$Y_var=="Hemauria"&plot_data$p<0.05)
eGFR_col<-filter(plot_data,plot_data$Y_var=="eGFR"&plot_data$p<0.05)
Creatinine_col<-filter(plot_data,plot_data$Y_var=="Creatinine"&plot_data$p<0.05)
IgA_col<-filter(plot_data,plot_data$Y_var=="IgA"&plot_data$p<0.05)
write.csv(M_col,"M_correlation.csv")
write.csv(E_col,"E_correlation.csv")
write.csv(S_col,"S_correlation.csv")
write.csv(T_col,"T_correlation.csv")
write.csv(C_col,"C_correlation.csv")
write.csv(Proteinuria_col,"Proteinuria_correlation.csv")
write.csv(Hemauria_col,"Hemauria_correlation.csv")
write.csv(Creatinine_col,"Creatinine_correlation.csv")
write.csv(IgA_col,"IgA_correlation.csv")
write.csv(eGFR_col,"eGFR_correlation.csv")


#manhattan_plot------------------
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
library(ggplot2)
library(dplyr)
library(stringr)
dat<-read.csv("correlation.csv")
dat$Y_var
dat <- dat %>%
  mutate(logP = -log10(pmax(p, 1e-300)),
    color_group = case_when(
      r > 0 & p < 0.05  ~ "positive",
      r < 0 & p < 0.05  ~ "negative",
      TRUE   ~ "zero"),
    Y_var = factor(Y_var, levels =c("Proteinuria","eGFR","Creatinine","Hemauria",
                                    "M lesion","E lesion","S lesion","T lesion","C lesion"))) %>%
  group_by(Y_var) %>%
  mutate(x_pos = as.integer(Y_var) + runif(n(), -0.42, 0.42)) %>%
  ungroup()
n_cat <- nlevels(dat$Y_var)
bottom_colors <-  c("#3B1B53","#EC5C6B","#F39B80","#EEE447",
                    "#90C577","#C77DB2","#8D7BB7",
                    "#1E77B3","#329E2A")

color_bar_df <- data.frame(
  xmin = 1:n_cat - 0.49,
  xmax = 1:n_cat + 0.49,
  ymin = -0.1,              
  ymax = 0,
  fill = bottom_colors)
sig_threshold <- 2.9
p <- ggplot(dat, aes(x = x_pos, y = logP)) +
  scale_fill_identity() +
  geom_point(aes(color = color_group),
    size = 1.8,
    alpha = 0.92,
    stroke = 0.2) +
  scale_color_manual(
    name = "",
    values = c(
      "positive" = "#d32f2f",
      "negative" = "#1976d2",
      "zero"     = "grey60" ),
    labels = c("Positive", "Negative"),
    breaks = c("positive", "negative"),
    guide = guide_legend(
      override.aes = list(size = 4, alpha = 1))) +
  geom_text_repel(
    data = . %>% filter(logP > sig_threshold),  
    aes(label = X_var),                       
    size = 4,
    color = "black",
    fontface = "bold",
    segment.color = "grey50",
    segment.size = 0.3,
    segment.alpha = 0.6,
    min.segment.length = 0,          
    box.padding = 0.4,
    point.padding = 0.5,
    max.overlaps = 2,                
    direction = "both",
    nudge_y = 0.3,                 
    force = 2,
    force_pull = 0.1) +
  geom_rect(data = color_bar_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
    inherit.aes = FALSE,
    color = NA) +
  geom_hline(yintercept = 1.3,   linetype = "dashed", color = "black", linewidth = 1) +
  scale_x_continuous(breaks = 1:n_cat,
    labels = levels(dat$Y_var),
    expand = expansion(add = c(0.7, 0.7))) +
  scale_y_continuous(
    limits = c(-0.1, 6),                   
    expand = expansion(mult = c(0, 0.06))) +
  theme_minimal(base_size = 18) +
  theme(axis.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      vjust = 0.5,
      size = 18,
      margin = margin(t = 12)),
    axis.title.x = element_blank(),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.6),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
    panel.border = element_rect(color = "grey80", fill = NA, linewidth = 0.5),
    plot.margin = margin(t = 15, r = 20, b = 90, l = 20),   # 底部留空间给彩条+标签
    plot.title = element_text(hjust = 0, size = 16, face = "bold", margin = margin(b = 15))) +
  labs(y = expression(-log[10](P)))
print(p)
ggsave(p,filename="manhattan_plot.tiff",  width = 16, height = 8, dpi = 400)
ggsave(p,filename="manhattan_plot.pdf",  width = 16, height = 8, dpi = 400)



#correlation---------------------------------------------------------------------------
library(tidyverse)
library(igraph)
library(ggraph)
library(tidygraph)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/")
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05)
colnames(data1)
data1<-data1[,c(3,156:160)]
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
#proteinuria--
protein<-read.csv("Proteinuria_correlation.csv")
data2<-inner_join(protein,data1,by="Genes")
colnames(data2)  #29
data2<-filter(data2,data2$FC*data2$r>0)  #20
plot_data <- data2 %>%
  arrange(desc(r)) %>%
  mutate(Gene = factor(Genes, levels = Genes))

p_dot <- ggplot(plot_data, aes(x = r, y = Gene)) +
  geom_point(aes(color = FC, size = -log10(FDR)), alpha = 0.9) +
  scale_color_gradient2(low = "#1E3A8A",     
    mid = "white",
    high = "#F8B394",     
    midpoint = 0,
    limits = c(-4, 4),  
    oob = scales::squish, 
    name = expression(log[2]~FC~(IgAN~vs~HC)))+
  scale_size_continuous(range = c(2.5, 9), name = expression(-log[10]~FDR)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  labs(x = "Correlation with Proteinuria (r)",y = "",title = "") +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 14), legend.position = "right")
print(p_dot)
p_lollipop <- ggplot(plot_data, aes(x = r, y = reorder(Gene, r))) + 
  geom_segment(aes(x = 0, xend = r, y = Gene, yend = Gene),
               color = "gray70", linewidth = 0.85) +
  geom_point(aes(color = ifelse(r > 0, "positive", "negative"), 
                 size = 12), alpha = 0.95) +
  scale_color_manual(values = c("positive" = "#F8B394",   
               "negative" = "#8FAADC"),name = "Correlation") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.7) +
  geom_text(aes(label = case_when(p < 0.001 ~ "***",p < 0.01  ~ "**",p < 0.05  ~ "*",TRUE  ~ "")), 
  hjust = ifelse(plot_data$r > 0, -0.3, 1.3), 
  size =6, fontface = "bold") +
  labs(x = "Correlation with Proteinuria (r)",y = "",title = "") +
  xlim(-1.0,0.6)+theme_bw() +
  theme(axis.text.y = element_text(size = 14),
    axis.text.x = element_text(size = 18),
    axis.title.x = element_text(size = 18),
    legend.position = "none",
    panel.grid.major.y = element_line(color = "gray92", linewidth = 0.5),
    panel.grid.minor = element_blank())
print(p_lollipop)
ggsave(p_dot,filename="proteinuria_dot.tiff",width = 6,height = 6,dpi = 300)
ggsave(p_dot,filename="proteinuria_dot.pdf",width = 6,height = 6,dpi = 300)
ggsave(p_lollipop,filename="proteinuria_lollipop.pdf",width = 5,height = 5,dpi = 300)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("Proteinuria_correlation.csv")
gene_list<-protein$Genes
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
write.csv(GO,"GO_proteinuria.csv")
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
  paste(symbols, collapse = "/")
}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_proteinuria.csv")
kegg1<-read.csv("KEGG_protein_figure.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.2e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
gradient <- colorRampPalette(c("#8FAADC", "#EFF5FB"))(8)
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar(stat = "identity", 
    width = 0.4, 
    fill = gradient, 
    linewidth = 0.2) +
  geom_text(aes(label = Description, x = 0),   
    hjust = 0,                         
    vjust = 0.5,                      
    size = 18 / .pt,                  
    color = "black") +
  labs(title = "",x = "Count",y = "Pathway" ) +
  xlim(0,8)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="kegg_proteinuria.tiff",bg = "transparent",width = 5,height = 6,dpi = 300)
ggsave(p1,filename="kegg_proteinuria.pdf",bg = "transparent",width = 5.5,height = 6,dpi = 300)
kegg1<-read.csv("Enrichment_proteinuria.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.1e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
p1 <- ggplot(kegg1, aes(x = Count, y = Description, fill = Sub)) +
  geom_bar(stat = "identity", 
           width = 0.6, 
           color = "white", 
           linewidth = 0.3) +
  scale_fill_manual(values = c("KEGG" = "#F8B394", "GOBP" = "#8FAADC"),  # 红色 KEGG，蓝色 GOBP
                    name = "Database") +
  geom_text(aes(label = Description, x = 0),   
    hjust = 0,                         
    vjust = 0.5,                      
    size = 16 / .pt,                  
    color = "black") +
  labs(title = "",
       x = "Count",
       y = "Pathway" ) +xlim(0,10)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5,size=20),
        axis.title.x = element_text(angle = 0, hjust = 0.5,size=20),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="Enrichment_proteinuria.pdf",width = 7,height = 5)
string_tsv <- read.delim("proteinuria.tsv")
string_filtered <- string_tsv %>%
  filter(combined_score >= 0.6)
ppi_data <- string_filtered %>%
  select(node1, node2, combined_score)
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score
rw_clusters <- cluster_walktrap(
  ppi_net, 
  weights = E(ppi_net)$weight, 
  steps = 30)
rw_membership <- data.frame(
  gene   = names(membership(rw_clusters)),
  module = as.integer(membership(rw_clusters)),
  method = "random_walk")
regulation_df <- read.csv("Proteinuria_correlation.csv") %>%
  select(name = Genes,fc   = r,FDR  = p) %>%
  mutate(trend = case_when( fc > 0 ~ "Up",fc < 0 ~ "Down",TRUE   ~ "NS"),
    trend = factor(trend, levels = c("Up", "Down", "NS")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend  = replace_na(trend, "NS"),
    module = factor(module))
edges_df <- ppi_data %>%
  select(from = node1, to = node2)
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") +
  geom_edge_link(color = "gray80",
    alpha = 0.5,
    linewidth = 0.5) +
  geom_node_point(aes(fill = module),
    shape = 21,
    size = 5,
    alpha = 0.8,
    colour = "transparent") +
  geom_node_text(aes(label = name, color = trend),
    size = 6,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE) +
  scale_color_manual(name = "Expression Trend",
    values = c("Up" = "darkred", "Down" = "navy", "NS" = "gray50")) +
  theme_graph(background = "transparent",
    foreground = "transparent") +
  theme(legend.position = "None")
print(p)
ggsave(p,filename="proteinuria_PPI.tiff",width = 5,height = 6,dpi = 300)
ggsave(p,filename="proteinuria_PPI.pdf",width = 6,height = 7,dpi = 300)

#eGFR--
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("eGFR_correlation.csv")
data2<-inner_join(protein,data1,by="Genes")
colnames(data2)  #29
data2<-filter(data2,data2$FC*data2$r<0)  #20
plot_data <- data2 %>%
  arrange(desc(r)) %>%
  mutate(Gene = factor(Genes, levels = Genes))
plot_data
p_dot <- ggplot(plot_data, aes(x = r, y = Gene)) +
  geom_point(aes(color = FC, size = -log10(FDR)), alpha = 0.9) +
  scale_color_gradient2(low = "#8FAADC",      
    mid = "white",
    high = "#F8B394",    
    midpoint = 0,
    limits = c(-5, 5),  
    oob = scales::squish, 
    name = expression(log[2]~FC~(IgAN~vs~HC)))+
  scale_size_continuous(range = c(2.5, 9), name = expression(-log[10]~FDR)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  labs(x = "Correlation with eGFR (r)",y = "",title = "") +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 14),legend.position = "right")
print(p_dot)
ggsave(p_dot,filename="egfr_dot.tiff",width = 6,height = 6,dpi = 300)
ggsave(p_dot,filename="egfr_dot.pdf",width = 6,height = 6,dpi = 300)

p_lollipop <- ggplot(plot_data, aes(x = r, y = reorder(Gene, r))) + 
  geom_segment(aes(x = 0, xend = r, y = Gene, yend = Gene),
               color = "gray70", linewidth = 0.85) +
  geom_point(aes(color = ifelse(r > 0, "positive", "negative"), 
                 size = 12), 
             alpha = 0.95) +
  scale_color_manual(values = c("positive" = "#F8B394",   
               "negative" = "#8FAADC"),name = "Correlation") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.7) +
  geom_text(aes(label = case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE        ~ "")), 
    hjust = ifelse(plot_data$r > 0, -0.3, 1.3), 
    size =6, fontface = "bold") +
  labs(x = "Correlation with eGFR (r)",y = "",title = "") +
  xlim(-0.5,0.5)+theme_bw() +
  theme(axis.text.y = element_text(size = 14),
        axis.text.x = element_text(size = 18),
        axis.title.x = element_text(size = 18),
        legend.position = "none",
        panel.grid.major.y = element_line(color = "gray92", linewidth = 0.5),
        panel.grid.minor = element_blank())
print(p_lollipop)
ggsave(p_lollipop,filename="eGFR_lollipop.pdf",width = 5,height = 5,dpi = 300)

protein<-read.csv("eGFR_correlation.csv")
gene_list<-protein$Genes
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
write.csv(GO,"GO_egfr.csv")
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
write.csv(KEGG,"KEGG_egfr.csv")
kegg1<-read.csv("KEGG_egfr.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.2e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
gradient <- colorRampPalette(c("#F8CBAD", "#FDF3ED"))(8)
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar( stat = "identity", 
    width = 0.4, 
    fill = gradient, 
    linewidth = 0.2) +
  geom_text(aes(label = Description, x = 0),   
    hjust = 0,                         
    vjust = 0.5,                      
    size = 18 / .pt,                  
    color = "black") +
  labs(title = "",x = "Count",y = "Pathway" ) +
  xlim(0,8)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="kegg_egfr.tiff",bg = "transparent",width = 5,height = 6,dpi = 300)
ggsave(p1,filename="kegg_egfr.pdf",bg = "transparent",width = 5,height = 6,dpi = 300)
kegg1<-read.csv("Enrichment_egfr.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.1e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar(stat = "identity", 
           width = 0.6, 
           color = "white", 
           fill="#8FAADC",
           linewidth = 0.3) +
  geom_text(
    aes(label = Description, x = 0),   
    hjust = 0,                         
    vjust = 0.5,                      
    size = 16 / .pt,                  
    color = "black") +
  labs(title = "",
       x = "Count",
       y = "Pathway" ) +
  scale_x_continuous(
    limits=c(0,12.5),
    breaks = c(0, 4,8, 12))+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5,size=20),
        axis.title.x = element_text(angle = 0, hjust = 0.5,size=20),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="Enrichment_egfr.pdf",width = 5,height = 5)

#ppi
string_tsv <- read.delim("egfr.tsv")
string_filtered <- string_tsv %>%
  filter(combined_score >= 0.5)
ppi_data <- string_filtered %>%
  select(node1, node2, combined_score)
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score
rw_clusters <- cluster_walktrap(
  ppi_net, 
  weights = E(ppi_net)$weight, 
  steps = 30)
rw_membership <- data.frame(
  gene   = names(membership(rw_clusters)),
  module = as.integer(membership(rw_clusters)),
  method = "random_walk")
regulation_df <- read.csv("eGFR_correlation.csv") %>%
  select(
    name = Genes,
    fc   = r,
    FDR  = p) %>%
  mutate(
    trend = case_when(
      fc > 0 ~ "Up",
      fc < 0 ~ "Down",
      TRUE   ~ "NS"),
    trend = factor(trend, levels = c("Up", "Down", "NS")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend  = replace_na(trend, "NS"),
    module = factor(module))
edges_df <- ppi_data %>%
  select(from = node1, to = node2)
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") +
  geom_edge_link(
    color = "gray80",
    alpha = 0.5,
    linewidth = 0.5) +
  geom_node_point(
    aes(fill = module),
    shape = 21,
    size = 5,
    alpha = 0.8,
    colour = "transparent") +
  geom_node_text(
    aes(label = name, color = trend),
    size = 6,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE) +
  scale_color_manual(
    name = "Expression Trend",
    values = c("Up" = "darkred", "Down" = "navy", "NS" = "gray50")) +
  theme_graph(
    background = "transparent",
    foreground = "transparent") +
  theme(legend.position = "None")
print(p)
ggsave(p,filename="egfr_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="egfr_PPI.pdf",width = 6,height = 7,dpi = 300)



#M-lesion
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/")
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05)
data1<-data1[,c(3,156:160)]
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("M_correlation.csv")
data2<-inner_join(protein,data1,by="Genes")
data2<-filter(data2,data2$FC*data2$r>0)  #22
plot_data <- data2 %>%arrange(desc(r)) %>%mutate(Gene = factor(Genes, levels = Genes))
p_dot <- ggplot(plot_data, aes(x = r, y = Gene)) +
  geom_point(aes(color = FC, size = -log10(FDR)), alpha = 0.9) +
  scale_color_gradient2(low = "#1E3A8A", mid = "white",high = "#F8B394",
    midpoint = 0,limits = c(-4, 4),   oob = scales::squish, 
    name = expression(log[2]~FC~(IgAN~vs~HC)))+
  scale_size_continuous(range = c(2.5, 9), name = expression(-log[10]~FDR)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  labs(x = "Correlation with M lesion (r)",y = "",title = "") +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 14),legend.position = "right")
print(p_dot)
ggsave(p_dot,filename="Mlesion_dot.tiff",width = 6,height = 6,dpi = 300)
ggsave(p_dot,filename="Mlesion_dot.pdf",width = 6,height = 6,dpi = 300)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("M_correlation.csv")
gene_list<-protein$Genes
enrich_go <- enrichGO(gene = gene_list,OrgDb = org.Hs.eg.db,keyType = "SYMBOL",ont = "ALL",                    
  pAdjustMethod = "fdr",pvalueCutoff = 0.05,qvalueCutoff = 0.2,readable = TRUE)
GO<-enrich_go@result
write.csv(GO,"GO_Mlesion.csv")
gene_symbol <- gene_list
entrez_ids <- mapIds(x = org.Hs.eg.db,keys = gene_symbol,column = "ENTREZID",keytype = "SYMBOL",      
  multiVals = "first")    
entrez_ids <- entrez_ids[!is.na(entrez_ids)]
enrich_kegg <- enrichKEGG(gene = entrez_ids,organism = "hsa",keyType = "kegg",       
  pvalueCutoff = 0.05,pAdjustMethod = "fdr",qvalueCutoff = 0.2)
KEGG<-enrich_kegg@result
entrez_to_symbol <- function(entrez_ids) {
  ids <- unlist(strsplit(entrez_ids, split = "/"))
  symbols <- mapIds(org.Hs.eg.db,keys = ids,column = "SYMBOL",
    keytype = "ENTREZID",multiVals = "first")
  paste(symbols, collapse = "/")}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_Mlesion.csv")
kegg1<-read.csv("KEGG_Mlesion_figure.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%mutate(p_label = sprintf("%.2e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
gradient <- colorRampPalette(c("#8FAADC", "#EFF5FB"))(8)
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar(stat = "identity", width = 0.4, fill = gradient, linewidth = 0.2) +
  geom_text(aes(label = Description, x = 0),hjust = 0,vjust = 0.5,size = 18 / .pt,color = "black") +
  labs(title = "",x = "Count",y = "Pathway" ) +
  xlim(0,12)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="kegg_Mlesion.tiff",bg = "transparent",width = 5,height = 6,dpi = 300)
ggsave(p1,filename="kegg_Mlesion.pdf",bg = "transparent",width = 5.5,height = 6,dpi = 300)
string_tsv <- read.delim("Mlesion.tsv")
string_filtered <- string_tsv %>%filter(combined_score >= 0.75)
ppi_data <- string_filtered %>%select(node1, node2, combined_score)
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score
rw_clusters <- cluster_walktrap(ppi_net, weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene   = names(membership(rw_clusters)),
  module = as.integer(membership(rw_clusters)),
  method = "random_walk")
regulation_df <- read.csv("M_correlation.csv") %>%
  select(name = Genes,fc   = r,FDR  = p) %>%
  mutate(trend = case_when(fc > 0 ~ "Up",fc < 0 ~ "Down",TRUE   ~ "NS"),
    trend = factor(trend, levels = c("Up", "Down", "NS")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(trend  = replace_na(trend, "NS"),module = factor(module))
edges_df <- ppi_data %>%select(from = node1, to = node2)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,edges = edges_df,directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") +
  geom_edge_link(color = "gray80",alpha = 0.5,linewidth = 0.5) +
  geom_node_point(aes(fill = module),shape = 21,size = 3,alpha = 0.8,colour = "transparent") +
  geom_node_text(aes(label = name, color = trend),size = 4,repel = TRUE, max.overlaps = 5,show.legend = TRUE) +
  scale_color_manual(name = "Expression Trend",
    values = c("Up" = "darkred", "Down" = "navy", "NS" = "gray50")) +
  theme_graph(background = "transparent",foreground = "transparent") +
  theme(legend.position = "None")
print(p)
ggsave(p,filename="Mlesion_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="Mlesion_PPI.pdf",width = 5,height = 5,dpi = 300)


#E-lesion-----------
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/")
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05)
data1<-data1[,c(3,156:160)]
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("E_correlation.csv")
data2<-inner_join(protein,data1,by="Genes")
data2<-filter(data2,data2$FC*data2$r>0)  #22
plot_data <- data2 %>%arrange(desc(r)) %>%mutate(Gene = factor(Genes, levels = Genes))
p_dot <- ggplot(plot_data, aes(x = r, y = Gene)) +
  geom_point(aes(color = FC, size = -log10(FDR)), alpha = 0.9) +
  scale_color_gradient2(low = "#1E3A8A", mid = "white",high = "#F8B394",
                        midpoint = 0,limits = c(-4, 4),   oob = scales::squish, 
                        name = expression(log[2]~FC~(IgAN~vs~HC)))+
  scale_size_continuous(range = c(2.5, 9), name = expression(-log[10]~FDR)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  labs(x = "Correlation with E lesion (r)",y = "",title = "") +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_text(size = 12),legend.position = "right")
print(p_dot)
ggsave(p_dot,filename="Elesion_dot.tiff",width = 6,height = 14,dpi = 300)
ggsave(p_dot,filename="Elesion_dot.pdf",width = 6,height = 14,dpi = 300)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("E_correlation.csv")
gene_list<-protein$Genes
enrich_go <- enrichGO(gene = gene_list,OrgDb = org.Hs.eg.db,keyType = "SYMBOL",ont = "ALL",                    
                      pAdjustMethod = "fdr",pvalueCutoff = 0.05,qvalueCutoff = 0.2,readable = TRUE)
GO<-enrich_go@result
write.csv(GO,"GO_Elesion.csv")
gene_symbol <- gene_list
entrez_ids <- mapIds(x = org.Hs.eg.db,keys = gene_symbol,column = "ENTREZID",keytype = "SYMBOL",      
                     multiVals = "first")    
entrez_ids <- entrez_ids[!is.na(entrez_ids)]
enrich_kegg <- enrichKEGG(gene = entrez_ids,organism = "hsa",keyType = "kegg",       
                          pvalueCutoff = 0.05,pAdjustMethod = "fdr",qvalueCutoff = 0.2)
KEGG<-enrich_kegg@result
entrez_to_symbol <- function(entrez_ids) {
  ids <- unlist(strsplit(entrez_ids, split = "/"))
  symbols <- mapIds(org.Hs.eg.db,keys = ids,column = "SYMBOL",
                    keytype = "ENTREZID",multiVals = "first")
  paste(symbols, collapse = "/")}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_Elesion.csv")
kegg1<-read.csv("KEGG_Elesion_figure.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%mutate(p_label = sprintf("%.2e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
gradient <- colorRampPalette(c("#8FAADC", "#EFF5FB"))(8)
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar(stat = "identity", width = 0.4, fill = gradient, linewidth = 0.2) +
  geom_text(aes(label = Description, x = 0),hjust = 0,vjust = 0.5,size = 18 / .pt,color = "black") +
  labs(title = "",x = "Count",y = "Pathway" ) +
  xlim(0,16)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="kegg_Elesion.tiff",bg = "transparent",width = 5,height = 6,dpi = 300)
ggsave(p1,filename="kegg_Elesion.pdf",bg = "transparent",width = 5.5,height = 6,dpi = 300)
string_tsv <- read.delim("Elesion.tsv")
string_filtered <- string_tsv %>%filter(combined_score >= 0.95)
ppi_data <- string_filtered %>%select(node1, node2, combined_score)
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score
rw_clusters <- cluster_walktrap(ppi_net, weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene   = names(membership(rw_clusters)),
                            module = as.integer(membership(rw_clusters)),
                            method = "random_walk")
regulation_df <- read.csv("E_correlation.csv") %>%
  select(name = Genes,fc   = r,FDR  = p) %>%
  mutate(trend = case_when(fc > 0 ~ "Up",fc < 0 ~ "Down",TRUE   ~ "NS"),
         trend = factor(trend, levels = c("Up", "Down", "NS")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(trend  = replace_na(trend, "NS"),module = factor(module))
edges_df <- ppi_data %>%select(from = node1, to = node2)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,edges = edges_df,directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") +
  geom_edge_link(color = "gray80",alpha = 0.5,linewidth = 0.5) +
  geom_node_point(aes(fill = module),shape = 21,size = 3,alpha = 0.8,colour = "transparent") +
  geom_node_text(aes(label = name, color = trend),size = 4,repel = TRUE, max.overlaps = 5,show.legend = TRUE) +
  scale_color_manual(name = "Expression Trend",
                     values = c("Up" = "darkred", "Down" = "navy", "NS" = "gray50")) +
  theme_graph(background = "transparent",foreground = "transparent") +
  theme(legend.position = "None")
print(p)
ggsave(p,filename="Elesion_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="Elesion_PPI.pdf",width = 5,height = 5,dpi = 300)


#S-lesion-----------
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/")
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05)
data1<-data1[,c(3,156:160)]
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("S_correlation.csv")
data2<-inner_join(protein,data1,by="Genes")
data2<-filter(data2,data2$FC*data2$r>0)  #22
plot_data <- data2 %>%arrange(desc(r)) %>%mutate(Gene = factor(Genes, levels = Genes))
p_dot <- ggplot(plot_data, aes(x = r, y = Gene)) +
  geom_point(aes(color = FC, size = -log10(FDR)), alpha = 0.9) +
  scale_color_gradient2(low = "#1E3A8A", mid = "white",high = "#F8B394",
                        midpoint = 0,limits = c(-4, 4),   oob = scales::squish, 
                        name = expression(log[2]~FC~(IgAN~vs~HC)))+
  scale_size_continuous(range = c(2.5, 9), name = expression(-log[10]~FDR)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  labs(x = "Correlation with S lesion (r)",y = "",title = "") +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_text(size = 12),legend.position = "right")
print(p_dot)
ggsave(p_dot,filename="Slesion_dot.tiff",width = 6,height = 5,dpi = 300)
ggsave(p_dot,filename="Slesion_dot.pdf",width = 6,height = 5,dpi = 300)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("S_correlation.csv")
gene_list<-protein$Genes
enrich_go <- enrichGO(gene = gene_list,OrgDb = org.Hs.eg.db,keyType = "SYMBOL",ont = "ALL",                    
                      pAdjustMethod = "fdr",pvalueCutoff = 0.05,qvalueCutoff = 0.2,readable = TRUE)
GO<-enrich_go@result
write.csv(GO,"GO_Slesion.csv")
gene_symbol <- gene_list
entrez_ids <- mapIds(x = org.Hs.eg.db,keys = gene_symbol,column = "ENTREZID",keytype = "SYMBOL",      
                     multiVals = "first")    
entrez_ids <- entrez_ids[!is.na(entrez_ids)]
enrich_kegg <- enrichKEGG(gene = entrez_ids,organism = "hsa",keyType = "kegg",       
                          pvalueCutoff = 0.05,pAdjustMethod = "fdr",qvalueCutoff = 0.2)
KEGG<-enrich_kegg@result
entrez_to_symbol <- function(entrez_ids) {
  ids <- unlist(strsplit(entrez_ids, split = "/"))
  symbols <- mapIds(org.Hs.eg.db,keys = ids,column = "SYMBOL",
                    keytype = "ENTREZID",multiVals = "first")
  paste(symbols, collapse = "/")}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_Slesion.csv")
kegg1<-read.csv("KEGG_Slesion_figure.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%mutate(p_label = sprintf("%.2e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
gradient <- colorRampPalette(c("#8FAADC", "#EFF5FB"))(8)
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar(stat = "identity", width = 0.4, fill = gradient, linewidth = 0.2) +
  geom_text(aes(label = Description, x = 0),hjust = 0,vjust = 0.5,size = 18 / .pt,color = "black") +
  labs(title = "",x = "Count",y = "Pathway" ) +
  xlim(0,10)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="kegg_Slesion.tiff",bg = "transparent",width = 5,height = 6,dpi = 300)
ggsave(p1,filename="kegg_Slesion.pdf",bg = "transparent",width = 5.5,height = 6,dpi = 300)
string_tsv <- read.delim("Slesion.tsv")
string_filtered <- string_tsv %>%filter(combined_score >= 0.6)
ppi_data <- string_filtered %>%select(node1, node2, combined_score)
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score
rw_clusters <- cluster_walktrap(ppi_net, weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene   = names(membership(rw_clusters)),
                            module = as.integer(membership(rw_clusters)),
                            method = "random_walk")
regulation_df <- read.csv("S_correlation.csv") %>%
  select(name = Genes,fc   = r,FDR  = p) %>%
  mutate(trend = case_when(fc > 0 ~ "Up",fc < 0 ~ "Down",TRUE   ~ "NS"),
         trend = factor(trend, levels = c("Up", "Down", "NS")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(trend  = replace_na(trend, "NS"),module = factor(module))
edges_df <- ppi_data %>%select(from = node1, to = node2)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,edges = edges_df,directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") +
  geom_edge_link(color = "gray80",alpha = 0.5,linewidth = 0.5) +
  geom_node_point(aes(fill = module),shape = 21,size = 3,alpha = 0.8,colour = "transparent") +
  geom_node_text(aes(label = name, color = trend),size = 4,repel = TRUE, max.overlaps = 5,show.legend = TRUE) +
  scale_color_manual(name = "Expression Trend",
                     values = c("Up" = "darkred", "Down" = "navy", "NS" = "gray50")) +
  theme_graph(background = "transparent",foreground = "transparent") +
  theme(legend.position = "None")
print(p)
ggsave(p,filename="Slesion_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="Slesion_PPI.pdf",width = 5,height = 5,dpi = 300)


#T-lesion-----------
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/")
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05)
data1<-data1[,c(3,156:160)]
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("T_correlation.csv")
data2<-inner_join(protein,data1,by="Genes")
data2<-filter(data2,data2$FC*data2$r>0)  #22
plot_data <- data2 %>%arrange(desc(r)) %>%mutate(Gene = factor(Genes, levels = Genes))
p_dot <- ggplot(plot_data, aes(x = r, y = Gene)) +
  geom_point(aes(color = FC, size = -log10(FDR)), alpha = 0.9) +
  scale_color_gradient2(low = "#1E3A8A", mid = "white",high = "#F8B394",
                        midpoint = 0,limits = c(-4, 4),   oob = scales::squish, 
                        name = expression(log[2]~FC~(IgAN~vs~HC)))+
  scale_size_continuous(range = c(2.5, 9), name = expression(-log[10]~FDR)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  labs(x = "Correlation with T lesion (r)",y = "",title = "") +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_text(size = 12),legend.position = "right")
print(p_dot)
ggsave(p_dot,filename="Tlesion_dot.tiff",width = 6,height = 5,dpi = 300)
ggsave(p_dot,filename="Tlesion_dot.pdf",width = 6,height = 5,dpi = 300)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("T_correlation.csv")
gene_list<-protein$Genes
enrich_go <- enrichGO(gene = gene_list,OrgDb = org.Hs.eg.db,keyType = "SYMBOL",ont = "ALL",                    
                      pAdjustMethod = "fdr",pvalueCutoff = 0.05,qvalueCutoff = 0.2,readable = TRUE)
GO<-enrich_go@result
write.csv(GO,"GO_Tlesion.csv")
gene_symbol <- gene_list
entrez_ids <- mapIds(x = org.Hs.eg.db,keys = gene_symbol,column = "ENTREZID",keytype = "SYMBOL",      
                     multiVals = "first")    
entrez_ids <- entrez_ids[!is.na(entrez_ids)]
enrich_kegg <- enrichKEGG(gene = entrez_ids,organism = "hsa",keyType = "kegg",       
                          pvalueCutoff = 0.05,pAdjustMethod = "fdr",qvalueCutoff = 0.2)
KEGG<-enrich_kegg@result
entrez_to_symbol <- function(entrez_ids) {
  ids <- unlist(strsplit(entrez_ids, split = "/"))
  symbols <- mapIds(org.Hs.eg.db,keys = ids,column = "SYMBOL",
                    keytype = "ENTREZID",multiVals = "first")
  paste(symbols, collapse = "/")}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_Tlesion.csv")
kegg1<-read.csv("KEGG_Tlesion_figure.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%mutate(p_label = sprintf("%.2e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
gradient <- colorRampPalette(c("#8FAADC", "#EFF5FB"))(8)
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar(stat = "identity", width = 0.4, fill = gradient, linewidth = 0.2) +
  geom_text(aes(label = Description, x = 0),hjust = 0,vjust = 0.5,size = 18 / .pt,color = "black") +
  labs(title = "",x = "Count",y = "Pathway" ) +
  xlim(0,15)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="kegg_Tlesion.tiff",bg = "transparent",width = 5,height = 6,dpi = 300)
ggsave(p1,filename="kegg_Tlesion.pdf",bg = "transparent",width = 5.5,height = 6,dpi = 300)
string_tsv <- read.delim("Tlesion.tsv")
string_filtered <- string_tsv %>%filter(combined_score >= 0.9)
ppi_data <- string_filtered %>%select(node1, node2, combined_score)
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score
rw_clusters <- cluster_walktrap(ppi_net, weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene   = names(membership(rw_clusters)),
                            module = as.integer(membership(rw_clusters)),
                            method = "random_walk")
regulation_df <- read.csv("T_correlation.csv") %>%
  select(name = Genes,fc   = r,FDR  = p) %>%
  mutate(trend = case_when(fc > 0 ~ "Up",fc < 0 ~ "Down",TRUE   ~ "NS"),
         trend = factor(trend, levels = c("Up", "Down", "NS")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(trend  = replace_na(trend, "NS"),module = factor(module))
edges_df <- ppi_data %>%select(from = node1, to = node2)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,edges = edges_df,directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") +
  geom_edge_link(color = "gray80",alpha = 0.5,linewidth = 0.5) +
  geom_node_point(aes(fill = module),shape = 21,size = 3,alpha = 0.8,colour = "transparent") +
  geom_node_text(aes(label = name, color = trend),size = 4,repel = TRUE, max.overlaps = 5,show.legend = TRUE) +
  scale_color_manual(name = "Expression Trend",
                     values = c("Up" = "darkred", "Down" = "navy", "NS" = "gray50")) +
  theme_graph(background = "transparent",foreground = "transparent") +
  theme(legend.position = "None")
print(p)
ggsave(p,filename="Tlesion_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="Tlesion_PPI.pdf",width = 5,height = 5,dpi = 300)



#C-lesion-----------
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/")
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05)
data1<-data1[,c(3,156:160)]
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("C_correlation.csv")
data2<-inner_join(protein,data1,by="Genes")
data2<-filter(data2,data2$FC*data2$r>0)  #22
plot_data <- data2 %>%arrange(desc(r)) %>%mutate(Gene = factor(Genes, levels = Genes))
p_dot <- ggplot(plot_data, aes(x = r, y = Gene)) +
  geom_point(aes(color = FC, size = -log10(FDR)), alpha = 0.9) +
  scale_color_gradient2(low = "#1E3A8A", mid = "white",high = "#F8B394",
                        midpoint = 0,limits = c(-4, 4),   oob = scales::squish, 
                        name = expression(log[2]~FC~(IgAN~vs~HC)))+
  scale_size_continuous(range = c(2.5, 9), name = expression(-log[10]~FDR)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  labs(x = "Correlation with C lesion (r)",y = "",title = "") +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_text(size = 12),legend.position = "right")
print(p_dot)
ggsave(p_dot,filename="Clesion_dot.tiff",width = 6,height = 5,dpi = 300)
ggsave(p_dot,filename="Clesion_dot.pdf",width = 6,height = 5,dpi = 300)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/correlation/")
protein<-read.csv("C_correlation.csv")
gene_list<-protein$Genes
enrich_go <- enrichGO(gene = gene_list,OrgDb = org.Hs.eg.db,keyType = "SYMBOL",ont = "ALL",                    
                      pAdjustMethod = "fdr",pvalueCutoff = 0.05,qvalueCutoff = 0.2,readable = TRUE)
GO<-enrich_go@result
write.csv(GO,"GO_Clesion.csv")
gene_symbol <- gene_list
entrez_ids <- mapIds(x = org.Hs.eg.db,keys = gene_symbol,column = "ENTREZID",keytype = "SYMBOL",      
                     multiVals = "first")    
entrez_ids <- entrez_ids[!is.na(entrez_ids)]
enrich_kegg <- enrichKEGG(gene = entrez_ids,organism = "hsa",keyType = "kegg",       
                          pvalueCutoff = 0.05,pAdjustMethod = "fdr",qvalueCutoff = 0.2)
KEGG<-enrich_kegg@result
entrez_to_symbol <- function(entrez_ids) {
  ids <- unlist(strsplit(entrez_ids, split = "/"))
  symbols <- mapIds(org.Hs.eg.db,keys = ids,column = "SYMBOL",
                    keytype = "ENTREZID",multiVals = "first")
  paste(symbols, collapse = "/")}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_Clesion.csv")
kegg1<-read.csv("KEGG_Clesion_figure.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%mutate(p_label = sprintf("%.2e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
gradient <- colorRampPalette(c("#8FAADC", "#EFF5FB"))(8)
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar(stat = "identity", width = 0.4, fill = gradient, linewidth = 0.2) +
  geom_text(aes(label = Description, x = 0),hjust = 0,vjust = 0.5,size = 18 / .pt,color = "black") +
  labs(title = "",x = "Count",y = "Pathway" ) +
  xlim(0,15)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
        axis.ticks.y = element_blank(),   
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm"),
        panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="kegg_Clesion.tiff",bg = "transparent",width = 5,height = 6,dpi = 300)
ggsave(p1,filename="kegg_Clesion.pdf",bg = "transparent",width = 5.5,height = 6,dpi = 300)
string_tsv <- read.delim("Clesion.tsv")
string_filtered <- string_tsv %>%filter(combined_score >= 0.75)
ppi_data <- string_filtered %>%select(node1, node2, combined_score)
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score
rw_clusters <- cluster_walktrap(ppi_net, weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene   = names(membership(rw_clusters)),
                            module = as.integer(membership(rw_clusters)),
                            method = "random_walk")
regulation_df <- read.csv("C_correlation.csv") %>%
  select(name = Genes,fc   = r,FDR  = p) %>%
  mutate(trend = case_when(fc > 0 ~ "Up",fc < 0 ~ "Down",TRUE   ~ "NS"),
         trend = factor(trend, levels = c("Up", "Down", "NS")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(trend  = replace_na(trend, "NS"),module = factor(module))
edges_df <- ppi_data %>%select(from = node1, to = node2)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,edges = edges_df,directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") +
  geom_edge_link(color = "gray80",alpha = 0.5,linewidth = 0.5) +
  geom_node_point(aes(fill = module),shape = 21,size = 3,alpha = 0.8,colour = "transparent") +
  geom_node_text(aes(label = name, color = trend),size = 4,repel = TRUE, max.overlaps = 5,show.legend = TRUE) +
  scale_color_manual(name = "Expression Trend",
                     values = c("Up" = "darkred", "Down" = "navy", "NS" = "gray50")) +
  theme_graph(background = "transparent",foreground = "transparent") +
  theme(legend.position = "None")
print(p)
ggsave(p,filename="Clesion_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="Clesion_PPI.pdf",width = 5,height = 5,dpi = 300)



#