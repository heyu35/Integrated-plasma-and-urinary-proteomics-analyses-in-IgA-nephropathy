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

setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/MEGENA_all/")
expr_norm <- read_excel("MEGENA_all.xlsx")
expr_norm<-expr_norm[,c(5:1837)]
set.seed(123) 
datExpr<-t(expr_norm)
datExpr<-as.data.frame(datExpr)
protein_sd <- apply(datExpr, 1, sd)
datExpr_filtered <- datExpr[protein_sd > 0, ]  
ijw <- calculate.correlation(datExpr_filtered, doPerm = 100, FDR.cutoff = 0.05)
el <- calculate.PFN(ijw[,1:3])
g <- graph_from_data_frame(el,directed = FALSE)
ecount(g)
MEGENA.output <- do.MEGENA(
  g = g,
  do.hubAnalysis = TRUE,
  remove.unsig = TRUE,
  mod.pval = 0.05,
  hub.pval = 0.05,
  n.perm = 100,
  doPar = FALSE)
output.summary <- MEGENA.ModuleSummary(MEGENA.output,
                                       mod.pvalue = 0.05,hub.pvalue = 0.05,
                                       min.size = 45,max.size =300,
                                       annot.table = NULL,id.col = NULL,symbol.col = NULL,
                                       output.sig = TRUE)
all_modules <- output.summary$modules
all_modules 
new_module_names <- paste0("M", 1:length(all_modules))
names(all_modules) <- new_module_names
save(g, MEGENA.output, output.summary, all_modules, 
     file = "MEGENA_analysis_results.RData")
load("MEGENA_analysis_results.RData")
module_df <- data.frame(
  Module = rep(names(all_modules), sapply(all_modules, length)), 
  Protein = unlist(all_modules),                                   
  stringsAsFactors = FALSE)
write.csv(module_df,"module_df.csv")
all_genes <- unlist(all_modules)
global_subgraph <- induced_subgraph(g, all_genes)
global_subgraph
node_module <- data.frame(
  gene = unlist(all_modules),  
  module = rep(
    names(all_modules),        
    sapply(all_modules, length)),
  stringsAsFactors = FALSE)
print(node_module)
V(global_subgraph)$module <- node_module$module[match(V(global_subgraph)$name, node_module$gene)]
set.seed(123)
layout_kk <- layout_with_kk(global_subgraph)
plot_df <- data.frame(
  x = layout_kk[, 1],      
  y = layout_kk[, 2],      
  module = V(global_subgraph)$module)
module_names <- unique(plot_df$module)
module_colors <- colorRampPalette(brewer.pal(12, "Set3"))(length(module_names))
names(module_colors) <- module_names
library(sjmisc)
module_centers <- plot_df %>%
  dplyr::group_by(module) %>%  
  dplyr::summarise(
    x = median(x), 
    y = median(y),
    .groups = "drop")
p <- ggplot(plot_df, aes(x = x, y = y)) +
  geom_point(
    aes(color = module),
    size = 4,
    alpha = 1,
    show.legend = FALSE) +
  geom_label(data = module_centers, 
             aes(x = x, y = y, label = module),  
             fontface = "bold",       
             size = 5,               
             color = "black",        
             fill = "white",          
             label.size = 0.2,      
             alpha = 1,               
             show.legend = FALSE) +
  scale_color_manual(
    values = module_colors) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", color = NA),
        plot.title = element_text(
          hjust = 0.05,
          size = 14,
          face = "bold",
          margin = margin(b = 10)))
print(p)
ggsave(p,filename="MEGENA.tiff",width = 6,height = 6,dpi = 300)
ggsave(p,filename="MEGENA.pdf",width = 6,height = 6,dpi = 300)

data_df<-read_excel("MEGENA_all.xlsx")
clinical_df <- data_df[, 1:4] %>%
  mutate(ID = as.character(ID))
colnames(clinical_df)
expr_matrix <- t(datExpr_filtered)        
rownames(expr_matrix) <- data_df$ID
all_genes <- colnames(expr_matrix)
mod_eigengenes <- lapply(names(all_modules), function(mod) {
  mod_genes <- all_modules[[mod]]
  mod_genes_present <- mod_genes[mod_genes %in% all_genes]
  if (length(mod_genes_present) < 2) {
    return(rowMeans(expr_matrix[, mod_genes_present, drop = FALSE], na.rm = TRUE))
  }
  mod_expr <- expr_matrix[, mod_genes_present, drop = FALSE]
  pc <- prcomp(mod_expr, center = TRUE, scale. = TRUE)
  ME <- pc$x[, 1]
  if (cor(ME, rowMeans(mod_expr, na.rm = TRUE)) < 0) ME <- -ME
  return(ME)
})
names(mod_eigengenes) <- names(all_modules)
module_eigengene_expr <- cbind(
  data.frame(ID = rownames(expr_matrix), stringsAsFactors = FALSE),
  as.data.frame(mod_eigengenes)
)
clinical_df$ID
module_eigengene_expr$ID
module_clinical <- left_join(module_eigengene_expr, clinical_df, by = "ID")
write.csv(module_clinical,"module_logisitic.csv")

#logistic 回归---------------------------------------------------------------
library(broom)
data <- read.csv("module_logisitic.csv")   
modules <- names(all_modules)              
result <- data.frame()
for (module in modules) {
  model <- glm(as.formula(paste0("Group ~ ", module, " + age + sex")),
               data = data, family = binomial(link = "logit"))
  est     <- coef(model)[2]
  se      <- summary(model)$coefficients[2, "Std. Error"]
  z       <- qnorm(0.975)
  or_val  <- exp(est)
  low_val <- exp(est - z * se)
  up_val  <- exp(est + z * se)
  p_val   <- summary(model)$coefficients[2, 4]
  result <- rbind(result, data.frame(
    module = module,
    p      = round(p_val, 3),
    OR     = sprintf("%.2f", or_val),
    low    = sprintf("%.2f", low_val),
    up     = sprintf("%.2f", up_val),
    CI     = sprintf("%.2f (%.2f - %.2f)", or_val, low_val, up_val),
    stringsAsFactors = FALSE
  ))}
result$FDR <- p.adjust(result$p, method = "BH")
result <- result[order(result$p), ]
result
write.csv(result, "log_result.csv", row.names = FALSE)

result1<-read.csv("forest_log.csv")
result1
result1$mean<-as.numeric(result1$mean)
result1$low<-as.numeric(result1$low)
result1$up<-as.numeric(result1$up)
a1<-result1[,c(1:4)]
a2<-result1[,5:6]
a1$` ` <- paste(rep(" ", 9), collapse = " ")
a1$`OR (95%CI)`<-a2$CI
a1$`FDR`<-a2$FDR
a1
tm<-forest_theme(ci_pch =20)
library(forestploter)
library(ggplot2)
fig1 <- forest(
  a1[, c(1, 5:7)],  
  est = result1$mean,
  lower = result1$low,
  upper = result1$up,  
  ci_column = 2,
  new_page = TRUE,
  graphwidth = unit(0.5, "npc"),
  sizes = 1,
  xlim=c(0.5,2.1),
  ticks_at = c(0.5, 1,1.5,2), 
  ref_line = 1,
  xlab = "OR (95% CI)",
  theme = tm)
fig1
fig1 <- add_border(fig1,part = "body", row = 0,gp = gpar(lwd = 2))
fig1 <- add_border(fig1,part = "body",where = "top", row = 0,gp = gpar(lwd = 2))
fig1 <- add_border(fig1,part = "body", row = 9,gp = gpar(lwd = 2))

fig1 <- edit_plot(fig1, row = c(1,2,4,6,7,9),
                  col=2,
                  which = "ci",
                  gp = gpar(col = "#104f8d",fill = "#104f8d"))
fig1 <- edit_plot(fig1, row = c(3,5,8),
                  col=2,
                  which = "ci",
                  gp = gpar(col = "darkred",fill = "darkred"))
fig1
ggsave(fig1,filename="forest.tiff",width = 5,height = 3,dpi = 300)
ggsave(fig1,filename="forest.pdf",width = 5,height = 3,dpi = 300)

#模块PPI--------------------------------
#M15--
library(tidygraph)
library(igraph)
library(ggraph)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/MEGENA_all/PPI/")

string_tsv<-read.delim("M15string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.95)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 4, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size =5,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "transparent"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="M15_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="M15_PPI.pdf",width = 7,height = 5,dpi = 300)

#M8--
library(tidygraph)
library(igraph)
library(ggraph)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/MEGENA_all/PPI/")
string_tsv<-read.delim("M8string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.9)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5
  ) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 4, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size = 5,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "transparent"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="M8_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="M8_PPI.pdf",width = 7,height = 5,dpi = 300)

#M13--
library(tidygraph)
library(igraph)
library(ggraph)
string_tsv<-read.delim("M13string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.7)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5
  ) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 3, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size = 4,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "black"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="M13_PPI.pdf",width = 5,height = 5,dpi = 300)
#M21--
library(tidygraph)
library(igraph)
library(ggraph)
string_tsv<-read.delim("PPI/M21string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.7)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5
  ) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 3, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size = 4,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "black"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="PPI/M21_PPI.pdf",width = 5,height = 5,dpi = 300)
ggsave(p,filename="PPI/M21_PPI.tiff",width = 5,height = 5,dpi = 300)

#M23--
library(tidygraph)
library(igraph)
library(ggraph)
string_tsv<-read.delim("M23string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.95)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5
  ) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 3, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size = 4,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "black"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="M23_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="M23_PPI.pdf",width = 5,height = 5,dpi = 300)

#M24--
library(tidygraph)
library(igraph)
library(ggraph)
string_tsv<-read.delim("M24string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.95)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5
  ) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 3, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size = 4,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "black"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="M24_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="M24_PPI.pdf",width = 5,height = 5,dpi = 300)

#M27--
library(tidygraph)
library(igraph)
library(ggraph)
string_tsv<-read.delim("M27string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.7)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5
  ) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 3, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size = 4,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "black"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="M27_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="M27_PPI.pdf",width = 5,height = 5,dpi = 300)

#M30--
library(tidygraph)
library(igraph)
library(ggraph)
string_tsv<-read.delim("M30string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.9)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5
  ) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 3, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size = 4,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "black"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="M30_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="M30_PPI.pdf",width = 5,height = 5,dpi = 300)

#M31--
library(tidygraph)
library(igraph)
library(ggraph)
string_tsv<-read.delim("M31string_interactions_short.tsv")
string_filtered<-filter(string_tsv,string_tsv$combined_score>=0.9)
ppi_data<-string_filtered[,c('node1', 'node2', 'combined_score')]
ppi_net <- graph_from_data_frame(
  d = ppi_data[, c("node1", "node2")],
  directed = FALSE,
  vertices = unique(c(ppi_data$node1, ppi_data$node2)))
E(ppi_net)$weight <- ppi_data$combined_score 
eb_clusters <- cluster_edge_betweenness(
  ppi_net,
  weights = E(ppi_net)$weight)
eb_membership <- data.frame(
  gene = names(membership(eb_clusters)),
  module = membership(eb_clusters),
  method = "edge_betweenness")
rw_clusters <- cluster_walktrap(
  ppi_net,
  weights = E(ppi_net)$weight,
  steps = 30)
rw_clusters
rw_membership <- data.frame(
  gene = names(membership(rw_clusters)),
  module = membership(rw_clusters),
  method = "random_walk")
edges_df <- ppi_data %>% select(from = node1, to = node2)
nodes_df <- rw_membership %>% select(name = gene, module = module)
regulation_df <- read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/normalized.xlsx") %>%
  select(
    name       = Genes,            
    fc         = FC,                  
    FDR        = FDR ) %>%
  mutate(
    trend = case_when(
      fc > 0            ~ "Up",     
      fc < 0            ~ "Down" ),
    trend = factor(trend, levels = c("Up", "Down")))
nodes_df <- rw_membership %>%
  select(name = gene, module) %>%
  left_join(regulation_df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "NS"),
    module = as.factor(module))
ppi_tidygraph <- tbl_graph(
  nodes = nodes_df,
  edges = edges_df,
  directed = FALSE
)
p <- ggraph(ppi_tidygraph, layout = "fr") + 
  geom_edge_link(
    color = "gray80", 
    alpha = 0.5, 
    linewidth = 0.5
  ) +
  geom_node_point(
    aes(fill = factor(module)), 
    shape = 21,  
    size = 3, 
    alpha = 0.8,
    colour = "transparent"  
  ) +
  geom_node_text(
    aes(label = name, color = trend),
    size = 4,
    repel = TRUE,
    max.overlaps = 5,
    show.legend = TRUE ) + 
  scale_fill_viridis_d(name = "Module") +  
  scale_color_manual(
    name   = "Expression Trend",
    values = c(
      "Up"   = "darkred",
      "Down" = "navy")) +
  theme_graph(
    background = "transparent",
    foreground = "black"
  ) +
  theme(legend.position = "none")  
print(p)
ggsave(p,filename="M31_PPI.tiff",width = 5,height = 5,dpi = 300)
ggsave(p,filename="M31_PPI.pdf",width = 5,height = 5,dpi = 300)

#临床指标----module
setwd("D:/Case-control proteomics/plasma/MEGENA/")
expr_norm <- read_excel("MEGENA.xlsx")
expr_norm<-expr_norm[,c(12:1844)]
set.seed(123) 
datExpr<-t(expr_norm)
datExpr<-as.data.frame(datExpr)
protein_sd <- apply(datExpr, 1, sd)
datExpr_filtered <- datExpr[protein_sd > 0, ]  #1811
ijw <- calculate.correlation(datExpr_filtered, doPerm = 100, FDR.cutoff = 0.2)
el <- calculate.PFN(ijw[,1:3])
g <- graph_from_data_frame(el,directed = FALSE)
ecount(g)
MEGENA.output <- do.MEGENA(
  g = g,
  do.hubAnalysis = TRUE,
  remove.unsig = TRUE,
  mod.pval = 0.05,
  hub.pval = 0.05,
  n.perm = 100,
  doPar = FALSE)
output.summary <- MEGENA.ModuleSummary(MEGENA.output,
                                       mod.pvalue = 0.05,hub.pvalue = 0.05,
                                       min.size = 50,max.size =300,
                                       annot.table = NULL,id.col = NULL,symbol.col = NULL,
                                       output.sig = TRUE)
all_modules <- output.summary$modules
all_modules 
new_module_names <- paste0("M", 1:length(all_modules))
names(all_modules) <- new_module_names
save(g, MEGENA.output, output.summary, all_modules, 
     file = "MEGENA_analysis_results.RData")
module_df <- data.frame(
  Module = rep(names(all_modules), sapply(all_modules, length)), 
  Protein = unlist(all_modules),                                   
  stringsAsFactors = FALSE)
write.csv(module_df,"module_df.csv")
all_genes <- unlist(all_modules)
global_subgraph <- induced_subgraph(g, all_genes)
global_subgraph
node_module <- data.frame(
  gene = unlist(all_modules),  
  module = rep(
    names(all_modules),        
    sapply(all_modules, length)),
  stringsAsFactors = FALSE)
print(node_module)
V(global_subgraph)$module <- node_module$module[match(V(global_subgraph)$name, node_module$gene)]
set.seed(123)
layout_kk <- layout_with_kk(global_subgraph)
plot_df <- data.frame(
  x = layout_kk[, 1],      
  y = layout_kk[, 2],      
  module = V(global_subgraph)$module)
module_names <- unique(plot_df$module)
module_colors <- colorRampPalette(brewer.pal(12, "Set3"))(length(module_names))
names(module_colors) <- module_names
library(sjmisc)
module_centers <- plot_df %>%
  dplyr::group_by(module) %>%  
  dplyr::summarise(
    x = median(x), 
    y = median(y),
    .groups = "drop")
p <- ggplot(plot_df, aes(x = x, y = y)) +
  geom_point(
    aes(color = module),
    size = 4,
    alpha = 1,
    show.legend = FALSE) +
  geom_label(data = module_centers, 
             aes(x = x, y = y, label = module),  
             fontface = "bold",       
             size = 5,               
             color = "black",        
             fill = "white",          
             label.size = 0.2,      
             alpha = 1,               
             show.legend = FALSE) +
  scale_color_manual(
    values = module_colors) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", color = NA),
        plot.title = element_text(
          hjust = 0.05,
          size = 14,
          face = "bold",
          margin = margin(b = 10)))
print(p)
ggsave(p,filename="MEGENA.tiff",width = 6,height = 6,dpi = 300)
#模块富集------------------------------------------------------------
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/MEGENA_all/")
#M8
data <- read.csv("module_df.csv")
data<-filter(data,data$Module=="M8")
gene_list<-data$Protein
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
write.csv(GO,"enrichment/GO_M8.csv")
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
write.csv(KEGG,"enrichment/KEGG_M8.csv")
kegg1<-read.csv("enrichment/Figure_M8.csv")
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
  geom_text(aes(x = Count+1.5,       
        label = p_label),
    hjust = 0,                           
    vjust = 0.5,
    size = 6,           
    color = "black") +
  geom_text(aes(label = Description, x = 0),   
    hjust = 0,                         
    vjust = 0.5,                      
    size = 18 / .pt,                  
    color = "black") +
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
ggsave(p1,filename="enrichment/KEGG_M8.tiff",bg = "transparent",width = 7,height = 5,dpi = 300)
ggsave(p1,filename="enrichment/KEGG_M8.pdf",bg = "transparent",width = 7,height = 5,dpi = 300)

kegg1<-read.csv("enrichment/Figure_M15.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.2e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
gradient <- colorRampPalette(c("#F8CBAD", "#FDF3ED"))(8)
p1 <- ggplot(kegg1, aes(x = Count, y = Description)) +
  geom_bar(stat = "identity",width = 0.4,fill = gradient,linewidth = 0.2) +
  geom_text(aes(x = 25,label = p_label),hjust = 0,vjust = 0.5,size = 6,color = "black") +
  geom_text(aes(label = Description, x = 0), hjust = 0, vjust = 0.5,size = 18 / .pt,color = "black") +
  labs(title = "",x = "Count",y = "Pathway" ) +
  xlim(0,30)+
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_blank(),   
    axis.ticks.y = element_blank(),   
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
    legend.position = "right",
    legend.key.size = unit(0.6, "cm"),
    panel.grid.minor = element_blank())
print(p1)
ggsave(p1,filename="enrichment/KEGG_M15.tiff",bg = "transparent",width = 7,height = 5,dpi = 300)
ggsave(p1,filename="enrichment/KEGG_M15.pdf",bg = "transparent",width = 7,height = 5,dpi = 300)

setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/MEGENA_all/")
#M15
kegg1<-read.csv("enrichment/Figure_M15.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.1e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
p1 <- ggplot(kegg1, aes(x = Count, y = Description, fill = Sub)) +
  geom_bar(stat = "identity", 
           width = 0.6, 
           color = "white", 
           linewidth = 0.3) +
  scale_fill_manual(values = c("KEGG" = "#D73027", "GOBP" = "#4575B4"),  # 红色 KEGG，蓝色 GOBP
                    name = "Database") +
  geom_text(aes(label = p_label, x = Count+3), 
            hjust = 1, 
            vjust = 0.5, 
            size = 4, 
            color = "black") +
  labs(title = "",x = "Gene Count", y = "") +
  xlim(c(0,22))+
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 0, size = 14),
    axis.text.y = element_text(size = 14),
    legend.position = "right",
    panel.grid.major.y = element_line(color = "grey90"))
print(p1)
ggsave(p1,filename="enrichment/Figure_M15.pdf",width = 10,height = 6)

#M8
kegg1<-read.csv("enrichment/Figure_M8.csv")
kegg1$p<--log10(kegg1$p.adjust)
kegg1 <- kegg1 %>%
  mutate(p_label = sprintf("%.1e", p.adjust),)
kegg1$Description<-factor(kegg1$Description,levels = rev(kegg1$Description))
p1 <- ggplot(kegg1, aes(x = Count, y = Description, fill = Sub)) +
  geom_bar(stat = "identity", 
           width = 0.6, 
           color = "white", 
           linewidth = 0.3) +
  scale_fill_manual(values = c("KEGG" = "#D73027", "GOBP" = "#4575B4"),  # 红色 KEGG，蓝色 GOBP
                    name = "Database") +
  geom_text(aes(label = p_label, x = Count+3), 
            hjust = 1, 
            vjust = 0.5, 
            size = 4, 
            color = "black") +
  labs(title = "",x = "Gene Count",y = "") +
  xlim(c(0,22))+
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 0, size = 14),
    axis.text.y = element_text(size = 14),
    legend.position = "right",
    panel.grid.major.y = element_line(color = "grey90"))
print(p1)
ggsave(p1,filename="enrichment/Figure_M8.pdf",width = 10,height = 6)
