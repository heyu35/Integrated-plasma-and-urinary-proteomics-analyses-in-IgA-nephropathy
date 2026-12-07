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
library(tidygraph)
library(igraph)
library(ggraph)

#tissue-especific----------------------
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/tissue expression/")
data<-read_excel("ARCHS4_Tissues_table.xlsx")
data$Term<-factor(data$Term,levels = rev(data$Term))
data$p<--log10(data$`Adjusted P-value`)
data<- data %>%
  mutate(
    p_label = sprintf("%.2e", `Adjusted P-value`),)
p1 <- ggplot(data, aes(x = p, y =Term)) +
  geom_bar(
    stat = "identity", 
    width = 0.4, 
    fill="#B66068",
    linewidth = 0.2
  ) +
  geom_text(
    aes(x = p+0.5,       
        label = p_label),
    hjust = 0,                           
    vjust = 0.5,
    size = 5,           
    color = "black"
  ) +
  labs(
    title = "",
    x = "-log10 (FDR)",
    y = "Tissue" ) +
  xlim(0,35)+
  theme_classic(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
    legend.position = "right",
    legend.key.size = unit(0.6, "cm"),
    panel.grid.minor = element_blank()
  )
print(p1)
ggsave(p1,filename="tissue-expression.pdf",bg = "transparent",width = 8,height = 5,dpi = 300)
#liver----------------------------------------
data<-read_excel("ARCHS4_Tissues_table.xlsx")
gene_list<-data$gene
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
write.csv(GO,"GO_liver.csv")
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
write.csv(KEGG,"KEGG_liver.csv")
enrich<-read.csv("KEGG_liver_figure.csv")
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
  theme_bw(base_size = 16) 
p
ggsave(p,filename="KEGG_liver.pdf",width = 7.5,height = 5)
#PPI——liver
string_tsv<-read.delim("PPI_liver.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.9)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(ppi_net, weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(ppi_net,weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,
  edges = edges_df,
  directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(color = "gray80", alpha = 0.5, linewidth = 0.5) +
  geom_node_point(aes(fill = factor(module)), shape = 21,size = 3, 
    alpha = 0.8,
    colour = "transparent") +
  geom_node_text(aes(label = name),size = 4,repel = TRUE,
    max.overlaps = 5,show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  theme_graph(
    background = "transparent",
    foreground = "transparent") +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="liver_PPI.pdf",width = 5,height = 5,dpi = 300)


#lung----------------------------------------
data<-read_excel("ARCHS4_Tissues_table.xlsx")
gene_list<-data$gene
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
write.csv(GO,"GO_lung.csv")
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
    multiVals = "first" )
  paste(symbols, collapse = "/")
}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_lung.csv")
enrich<-read.csv("KEGG_lung_figure.csv")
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
  theme_bw(base_size = 16) 
p
ggsave(p,filename="KEGG_lung.pdf",width = 7.5,height = 5)
#PPI——lung
string_tsv<-read.delim("PPI_lung.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.9)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(ppi_net, weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(ppi_net,weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene = names(membership(rw_clusters)),
                            module = membership(rw_clusters),
                            method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,
                           edges = edges_df,
                           directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(color = "gray80", alpha = 0.5, linewidth = 0.5) +
  geom_node_point(aes(fill = factor(module)), shape = 21,size = 3, 
                  alpha = 0.8,
                  colour = "transparent") +
  geom_node_text(aes(label = name),size = 4,repel = TRUE,
                 max.overlaps = 5,show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  theme_graph(
    background = "transparent",
    foreground = "transparent") +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="lung_PPI.pdf",width = 5,height = 5,dpi = 300)

#small intestine-------------------------
data<-read_excel("ARCHS4_Tissues_table.xlsx")
gene_list<-data$gene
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
write.csv(GO,"GO_smallintestine.csv")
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
write.csv(KEGG,"KEGG_smallintestine.csv")
enrich<-read.csv("KEGG_smallintestine_figure.csv")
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
  theme_bw(base_size = 16) 
p
ggsave(p,filename="KEGG_smallintestine.pdf",width = 7.5,height = 5)
#PPI——smallintestine
string_tsv<-read.delim("PPI_smallintestine.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.9)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(ppi_net, weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(ppi_net,weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene = names(membership(rw_clusters)),
                            module = membership(rw_clusters),
                            method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,
                           edges = edges_df,
                           directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(color = "gray80", alpha = 0.5, linewidth = 0.5) +
  geom_node_point(aes(fill = factor(module)), shape = 21,size = 3, 
                  alpha = 0.8,
                  colour = "transparent") +
  geom_node_text(aes(label = name),size = 4,repel = TRUE,
                 max.overlaps = 5,show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  theme_graph(
    background = "transparent",
    foreground = "transparent") +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="smallintestine_PPI.pdf",width = 5,height = 5,dpi = 300)

#colon------------------------------
data<-read_excel("ARCHS4_Tissues_table.xlsx")
gene_list<-data$gene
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
write.csv(GO,"GO_colon.csv")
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
    multiVals = "first"  
  )
  paste(symbols, collapse = "/")
}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_colon.csv")
enrich<-read.csv("KEGG_smallintestine_figure.csv")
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
  theme_bw(base_size = 16) 
p
ggsave(p,filename="KEGG_colon.pdf",width = 7.5,height = 5)
#PPI——colon
string_tsv<-read.delim("PPI_colon.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.9)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(ppi_net, weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(ppi_net,weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene = names(membership(rw_clusters)),
                            module = membership(rw_clusters),
                            method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,
                           edges = edges_df,
                           directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(color = "gray80", alpha = 0.5, linewidth = 0.5) +
  geom_node_point(aes(fill = factor(module)), shape = 21,size = 3, 
                  alpha = 0.8,
                  colour = "transparent") +
  geom_node_text(aes(label = name),size = 4,repel = TRUE,
                 max.overlaps = 5,show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  theme_graph(
    background = "transparent",
    foreground = "transparent") +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="colon_PPI.pdf",width = 5,height = 5,dpi = 300)

#Adipose--------------------------
data<-read_excel("ARCHS4_Tissues_table.xlsx")
gene_list<-data$gene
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
write.csv(GO,"GO_Adipose.csv")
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
    multiVals = "first"  
  )
  paste(symbols, collapse = "/")
}
KEGG$geneSymbol <- sapply(KEGG$geneID, entrez_to_symbol)
write.csv(KEGG,"KEGG_Adipose.csv")
enrich<-read.csv("KEGG_Adipose_figure.csv")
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
  theme_bw(base_size = 16) 
p
ggsave(p,filename="KEGG_Adipose.pdf",width = 7.5,height = 5)
#PPI——Adipose
string_tsv<-read.delim("PPI_Adipose.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.9)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(ppi_net, weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(ppi_net,weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene = names(membership(rw_clusters)),
                            module = membership(rw_clusters),
                            method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,
                           edges = edges_df,
                           directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(color = "gray80", alpha = 0.5, linewidth = 0.5) +
  geom_node_point(aes(fill = factor(module)), shape = 21,size = 3, 
                  alpha = 0.8,
                  colour = "transparent") +
  geom_node_text(aes(label = name),size = 4,repel = TRUE,
                 max.overlaps = 5,show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  theme_graph(
    background = "transparent",
    foreground = "transparent") +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="Adipose_PPI.pdf",width = 5,height = 5,dpi = 300)
#blood---------------------
data<-read_excel("ARCHS4_Tissues_table.xlsx")
gene_list<-data$gene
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
write.csv(GO,"GO_blood.csv")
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
write.csv(KEGG,"KEGG_blood.csv")
enrich<-read.csv("KEGG_blood_figure.csv")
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
  geom_point(aes(size = Count, color = GeneRatio)) +  # 气泡透明度
  scale_color_gradient(low = "blue", high = "red") +  # 颜色梯度
  labs(x = expression(-log[10]~FDR))+
  theme_bw(base_size = 16) 
p
ggsave(p,filename="KEGG_blood.pdf",width = 7.5,height = 5)
#PPI——blood
string_tsv<-read.delim("PPI_blood.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.5)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(d = ppi_data[, c("node1", "node2")],directed = FALSE,
                                 vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(ppi_net, weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(ppi_net,weights = E(ppi_net)$weight,steps = 30)
rw_membership <- data.frame(gene = names(membership(rw_clusters)),
                            module = membership(rw_clusters),
                            method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
ppi_tidygraph <- tbl_graph(nodes = nodes_df,
                           edges = edges_df,
                           directed = FALSE)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(color = "gray80", alpha = 0.5, linewidth = 0.5) +
  geom_node_point(aes(fill = factor(module)), shape = 21,size = 3, 
                  alpha = 0.8,
                  colour = "transparent") +
  geom_node_text(aes(label = name),size = 4,repel = TRUE,
                 max.overlaps = 5,show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  theme_graph(
    background = "transparent",
    foreground = "transparent") +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="blood_PPI.pdf",width = 5,height = 5,dpi = 300)


library(data.table)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/")
gtex <- fread("tissue expression/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct", skip=2)
setnames(gtex, c("Name", "Description"), c("Ensembl", "Gene"))
data <- read_excel("normalized.xlsx")
data$FDR<-as.numeric(data$FDR)
data1<-filter(data,data$FDR<0.05&data$FC>0) 
gene_list<-data1$Genes
gtex_mat <- gtex[Gene %in% gene_list, !c("Ensembl", "Gene"), with=FALSE] %>% as.matrix()
rownames(gtex_mat) <- gtex[Gene %in% gene_list, Gene]
gtex_mat <- gtex_mat[!duplicated(rownames(gtex_mat)), ]
gtex_log <- log2(gtex_mat + 1)
write.csv(gtex_log,"tissue expression/tissue_high.csv")
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/tissue expression/")
gtex <- fread("GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct", skip=2)
setnames(gtex, c("Name", "Description"), c("Ensembl", "Gene"))
high_liver_data <- read.csv("tissue_high_liver.csv")
gene_list <- high_liver_data$gene       
tissue_data <- read.csv("tissue.csv")
tissue_genes <- tissue_data$tissue 
tissue_genes 
selected_cols <- c("Ensembl", "Gene", intersect(tissue_genes, names(gtex)))
gtex_mat <- gtex[Gene %in% gene_list, ..selected_cols]
gtex_mat <- gtex_mat[!duplicated(rownames(gtex_mat)), ]
numeric_mat <- as.matrix(gtex_mat[, -c("Ensembl", "Gene")])
gtex_log <- log2(numeric_mat + 1)
rownames(gtex_log) <- gtex_mat$Gene
library(pheatmap)
library(RColorBrewer)
row_vars <- apply(gtex_log, 1, var, na.rm = TRUE)
min_var <- 0                  
gtex_log <- gtex_log[row_vars > min_var & !is.na(row_vars), ]
pheatmap(gtex_log,
         scale = "row",         
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         main = "",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         fontsize_row = 10,
         fontsize_col = 12,
         treeheight_row = 80,
         treeheight_col = 60,
         show_rownames = TRUE,
         show_colnames = TRUE)
gtex_log_t <- t(gtex_log)
row_vars <- apply(gtex_log_t, 1, var, na.rm = TRUE)
min_var <- 0
gtex_log_t <- gtex_log_t[row_vars > min_var & !is.na(row_vars), ]
pheatmap(gtex_log_t,
         scale = "column",         
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         main = "",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         fontsize_row = 12,
         fontsize_col = 10,
         treeheight_row = 80,
         treeheight_col = 60,
         show_rownames = TRUE,
         show_colnames = TRUE)


setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/tissue expression/")
gtex <- fread("GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct", skip=2)
setnames(gtex, c("Name", "Description"), c("Ensembl", "Gene"))
high_liver_data <- read.csv("tissue_high_blood.csv")
gene_list <- high_liver_data$gene       
tissue_data <- read.csv("tissue.csv")
tissue_genes <- tissue_data$tissue 
tissue_genes 
selected_cols <- c("Ensembl", "Gene", intersect(tissue_genes, names(gtex)))
gtex_mat <- gtex[Gene %in% gene_list, ..selected_cols]
gtex_mat <- gtex_mat[!duplicated(rownames(gtex_mat)), ]
numeric_mat <- as.matrix(gtex_mat[, -c("Ensembl", "Gene")])
gtex_log <- log2(numeric_mat + 1)
rownames(gtex_log) <- gtex_mat$Gene
library(pheatmap)
library(RColorBrewer)
row_vars <- apply(gtex_log, 1, var, na.rm = TRUE)
min_var <- 0                  
gtex_log <- gtex_log[row_vars > min_var & !is.na(row_vars), ]
pheatmap(gtex_log,
         scale = "row",         
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         main = "",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         fontsize_row = 10,
         fontsize_col = 12,
         treeheight_row = 80,
         treeheight_col = 60,
         show_rownames = TRUE,
         show_colnames = TRUE)
gtex_log_t <- t(gtex_log)
row_vars <- apply(gtex_log_t, 1, var, na.rm = TRUE)
min_var <- 0
gtex_log_t <- gtex_log_t[row_vars > min_var & !is.na(row_vars), ]
pheatmap(gtex_log_t,
         scale = "column",         
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         main = "",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         fontsize_row = 12,
         fontsize_col = 12,
         treeheight_row = 80,
         treeheight_col = 60,
         show_rownames = TRUE,
         show_colnames = TRUE)




data1<-filter(data,data$FDR<0.05&data$FC<0) 
gene_list<-data1$Genes
gtex_mat <- gtex[Gene %in% gene_list, !c("Ensembl", "Gene"), with=FALSE] %>% as.matrix()
rownames(gtex_mat) <- gtex[Gene %in% gene_list, Gene]
gtex_mat <- gtex_mat[!duplicated(rownames(gtex_mat)), ]
gtex_log <- log2(gtex_mat + 1)
library(pheatmap)
library(RColorBrewer)
row_vars <- apply(gtex_log, 1, var, na.rm = TRUE)
min_var <- 0                  
gtex_log <- gtex_log[row_vars > min_var & !is.na(row_vars), ]
pheatmap(gtex_log,
         scale = "row",         
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         main = "",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         fontsize_row = 6,
         fontsize_col = 8,
         treeheight_row = 80,
         treeheight_col = 60,
         show_rownames = TRUE,
         show_colnames = TRUE)
write.csv(gtex_log,"tissue expression/tissue_low.csv")