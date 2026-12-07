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
library(survival)
library(survminer)
library(tidyr)
library(reshape2)
library(readxl)
library(reshape2)
library(ggplot2)
library(psych)
setwd("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/预后/")
library(readxl)
library(survival)
library(dplyr)

library(readxl)
library(survival)
library(dplyr)
library(forestplot)

data <- read.csv("cox_model.csv")
protein <- read_excel("proteinlist.xlsx")
proteins <- as.character(protein$protein)

result_list <- list()
failed_proteins <- c()

for (prot in proteins) {
  tmp <- data %>%
    filter(!is.na(.data[[prot]]), !is.na(fuduration), !is.na(Outcome))
  n_valid <- nrow(tmp)
  tmp$tertile <- cut(
    tmp[[prot]],
    breaks = quantile(tmp[[prot]], probs = seq(0, 1, 1/3), na.rm = TRUE),
    include.lowest = TRUE,
    labels = paste0("Q", 1:3))
  
  summary_tab <- tmp %>%
    group_by(tertile) %>%
    summarise(
      Events = sum(Outcome, na.rm = TRUE),
      Patients = n(),
      Person_days = sum(fuduration, na.rm = TRUE),
      .groups = "drop") %>%
    mutate(Person_years = Person_days / 365.25,
      Event_rate = (Events / Person_years) * 100,
      Events_patients = paste0(Events, "/", Patients, " (", round(Events / Patients * 100, 1), ")"))
  
  summary_tab <- summary_tab[match(paste0("Q", 1:3), summary_tab$tertile), ]
  
  tmp$prot_cont <- tmp[[prot]]
  
  tryCatch({tmp$tertile <- relevel(factor(tmp$tertile), ref = "Q1")
    cox1_cat  <- coxph(Surv(fuduration, Outcome) ~ tertile , data = tmp)
    cox1_cont <- coxph(Surv(fuduration, Outcome) ~ prot_cont , data = tmp)
    cox2_cat  <- coxph(Surv(fuduration, Outcome) ~ tertile + age + Sex , data = tmp)
    cox2_cont <- coxph(Surv(fuduration, Outcome) ~ prot_cont + age + Sex , data = tmp)
    extract_hr_p <- function(model, term) {
      s <- summary(model)
      idx <- which(rownames(s$conf.int) == term)
      if (length(idx) == 0) return(list(HR = NA, P = NA))
      hr <- sprintf("%.2f (%.2f to %.2f)", 
                    s$conf.int[idx, 1], s$conf.int[idx, 3], s$conf.int[idx, 4])
      p <- s$coefficients[idx, 5]
      p_fmt <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
      list(HR = hr, P = p_fmt)}
    r1_q2 <- extract_hr_p(cox1_cat, "tertileQ2")
    r1_q3 <- extract_hr_p(cox1_cat, "tertileQ3")
    r2_q2 <- extract_hr_p(cox2_cat, "tertileQ2")
    r2_q3 <- extract_hr_p(cox2_cat, "tertileQ3")
    r1_cont <- extract_hr_p(cox1_cont, "prot_cont")
    r2_cont <- extract_hr_p(cox2_cont, "prot_cont")
    res <- data.frame(
      protein = prot,
      Tertile = c("Q1", "Q2", "Q3", "Continuous"),
      Events_patients = c(summary_tab$Events_patients,
                          paste0(sum(tmp$Outcome), "/", n_valid, " (", round(mean(tmp$Outcome) * 100, 1), ")")),
      Event_rate = c(summary_tab$Event_rate,
                     (sum(tmp$Outcome) / (sum(tmp$fuduration) / 365.25)) * 100),
      Model1_HR = c("(ref)", r1_q2$HR, r1_q3$HR, r1_cont$HR),
      Model1_P  = c("", r1_q2$P, r1_q3$P, r1_cont$P),
      Model2_HR = c("(ref)", r2_q2$HR, r2_q3$HR, r2_cont$HR),
      Model2_P  = c("", r2_q2$P, r2_q3$P, r2_cont$P),
      stringsAsFactors = FALSE
    )
    
    result_list[[prot]] <- res
  }, error = function(e) {
    message("error: ", prot, " → ", e$message)
    failed_proteins <<- c(failed_proteins, prot)
  })
}

final_result <- bind_rows(result_list)
print(final_result)

if (length(failed_proteins) > 0) {
  cat("\nerror：\n")
  print(failed_proteins)
}
write.csv(final_result,"cox_final.csv")
library(survival)
library(survminer)
library(ggplot2)
sig_proteins <- result1 %>% 
  filter(pvalue < 0.05) %>% 
  pull(protein)
dir.create("cuminc_plots", showWarnings = FALSE)
for (prot in sig_proteins) {
  tmp <- data
  med <- median(tmp[[prot]], na.rm = TRUE)
  tmp$group <- ifelse(tmp[[prot]] > med, "High", "Low")
  tmp$group <- factor(tmp$group, levels = c("Low", "High"))
  fit <- survfit(Surv(fuduration, Outcome) ~ group, data = tmp)
  p <- ggsurvplot(
    fit,
    data = tmp,
    fun = "event",                   
    risk.table = TRUE,               
    pval = TRUE,                     
    conf.int = TRUE,                 
    legend.title = prot,
    legend.labs = c("Low", "High"),
    xlab = "Follow-up time",
    ylab = "Cumulative primary outcome incidence",
    break.time.by = 365,              
    palette = c("#2E9FDF", "#E7B800"),
    ggtheme = theme_bw())
  ggsave(
    filename = paste0("cuminc_plots/", prot, "_cuminc.pdf"),
    plot = p$plot,                   
    width = 7, height = 5.5)
}
library(forestploter)
result1<-read.csv("cox_final.csv")
result1
result1$mean<-as.numeric(result1$mean)
result1$low<-as.numeric(result1$low)
result1$up<-as.numeric(result1$up)
a1<-result1[,c(1:7)]
a2<-result1[,8:9]
a1$` ` <- paste(rep(" ", 20), collapse = " ")
a1$`HR (95%CI)`<-a2$HR..95.CI.
a1$`P value`<-a2$P
a1
tm<-forest_theme(ci_pch =20)

fig1 <- forest(
  a1[, c(1:4,8:10)],  
  est = result1$mean,
  lower = result1$low,
  upper = result1$up,  
  ci_column = 5,
  new_page = TRUE,
  graphwidth = unit(0.5, "npc"),
  sizes = 1.5,
  xlim=c(0,8),
  x_trans="log2",
  ticks_at = c(0.4, 1,2,4,8), 
  ref_line = 1,
  xlab = "HR (95% CI)",
  theme = tm
)
fig1
fig1 <- add_border(fig1,part = "body", row = 0,gp = gpar(lwd = 2))
fig1 <- add_border(fig1,part = "body",where = "top", row = 0,gp = gpar(lwd = 2))
fig1 <- add_border(fig1,part = "body", row = 15,gp = gpar(lwd = 2))
fig1
fig1 <- edit_plot(fig1, row = c(3,11,12,15),
                  col=5,
                  which = "ci",
                  gp = gpar(col = "darkred",fill = "darkred"))
fig1
ggsave(fig1,filename="forest.pdf",width = 10,height = 6,dpi = 300)

data<-read.csv("cox_model.csv")
protein<-read_excel("proteinlist.xlsx")
X <-data[,protein$protein] 
colnames(data)
Y1<-data[, c( "M", "E", "S", "T", "C")]  #分类
Y2<-data[, c("eGFR.v4", "urine.protein.v4",
                        "eGFR.decline.12m.","Proteinuria.increase..12m." )] #连续

rownames(X) <- NULL
rownames(Y1) <- NULL
rownames(Y2) <- NULL
X[]  <- lapply(X,  as.numeric)
Y1[] <- lapply(Y1, as.numeric)
Y2[] <- lapply(Y2, as.numeric)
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
r_long <- reshape2::melt(r_matrix, varnames = c("X_var", "Y_var"), value.name = "r")
p_long <- reshape2::melt(p_signif, varnames = c("X_var", "Y_var"), value.name = "p_signif")
plot_data <- cbind(r_long, p_signif = p_long$p_signif)
plot_data$Y_var <- as.character(plot_data$Y_var)
#plot_data$Y_var <- ifelse(plot_data$Y_var == "hemauria", "Hematuria", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "M", "M lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "E", "E lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "S", "S lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "T", "T lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "C", "C lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "eGFR.v4", "eGFR", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "urine.protein.v4", "Proteinuria", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "eGFR.decline.6m.", "eGFR decline (6m)", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "Proteinuria.increase..6m.", "Proteinuria increase (6m)", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "eGFR.decline.12m.", "eGFR decline", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "Proteinuria.increase..12m.", "Proteinuria increase", plot_data$Y_var)
new_order <- c(
  "eGFR", "Proteinuria", "Hematuria", "M lesion", "E lesion", "S lesion",
  "T lesion", "C lesion", "eGFR decline (6m)", "Proteinuria increase (6m)",
  "eGFR decline", "Proteinuria increase")
plot_data$Y_var<-factor(plot_data$Y_var,levels =new_order )

p <- ggplot(plot_data, aes(y = X_var, x = Y_var, fill = r)) +
  geom_tile(color = "white", size = 0.2) +
  geom_text(aes(label = p_signif), size =4) +  
  scale_fill_gradient2(
    low = "#2c7fb8", mid = "white", high = "#e41a1c",
    midpoint = 0, limits = c(-1, 1), na.value = "grey90"
  ) +
  labs(x = "", y = "", fill = "r") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, size = 14,hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 18))
print(p)
ggsave(p,filename="Correlation_testing.pdf",width = 7.5,height = 3.5)


data<-read_excel("/Users/heyu/Desktop/蛋白质组学/Case-control proteomics/plasma/MEGENA/MEGENA.xlsx")
colnames(data)
X <-data[,protein$protein] 
colnames(data)
Y1 <- data[,c("M", "E", "S", "T", "C")]
Y2 <- data[,c("Proteinuria", "Hemauria","eGFR",
                     "Creatinine","IgA" )]
rownames(X) <- NULL
rownames(Y1) <- NULL
rownames(Y2) <- NULL
X[]  <- lapply(X,  as.numeric)
Y1[] <- lapply(Y1, as.numeric)
Y2[] <- lapply(Y2, as.numeric)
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
p_long <- melt(p_signif, varnames = c("X_var", "Y_var"), value.name = "p_signif")
plot_data <- cbind(r_long, p_signif = p_long$p_signif)
plot_data$Y_var <- as.character(plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "M", "M lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "E", "E lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "S", "S lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "T", "T lesion", plot_data$Y_var)
plot_data$Y_var <- ifelse(plot_data$Y_var == "C", "C lesion", plot_data$Y_var)
new_order <- c(
  "eGFR", "Proteinuria", "Hematuria", "M lesion", "E lesion", "S lesion",
  "T lesion", "C lesion")
plot_data$Y_var<-factor(plot_data$Y_var,levels =new_order )

p <- ggplot(plot_data, aes(x = X_var, y = Y_var, fill = r)) +
  geom_tile(color = "white", size = 0.2) +
  geom_text(aes(label = p_signif), size =4) +   
  scale_fill_gradient2(
    low = "#2c7fb8", mid = "white", high = "#e41a1c",
    midpoint = 0, limits = c(-1, 1), na.value = "grey90"
  ) +
  labs(x = "", y = "", fill = "r") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, size = 14,hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 18))
print(p)