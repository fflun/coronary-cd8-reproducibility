library(openxlsx)
library(scales)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(ggpubr)
library(dplyr)
library(tidyverse)
library(rstatix)

data_path = "~/Documents/Jerome/Kirby/HCV"
colours_list = c(brewer.pal(9, "Set1"),
                 brewer.pal(12, "Set3"))
setwd(data_path)

# import data
data <- read.xlsx("FullDataAnalysisPlan_June2022.xlsx",sheet=1,startRow = 1, skipEmptyRows = FALSE)#, cols=c(1:7))

# process data
data <- data %>% filter(DPI > 0)

data$DiseaseOutcome <- gsub("Ch","(Chronics)",data$DiseaseOutcome)
data$DiseaseOutcome <- gsub("Cl","(Clearers)",data$DiseaseOutcome)

data$isdex <- "HCV-specific"
data$isdex[which(data$Epitope == "DEXNEGCD8")] <- "Total CD8"

colnames(data)[26] <- "OLDCD127"
#rename columns as required
colnames(data)[22] <- "twoB4pos"
colnames(data)[28] <- "CD160"
colnames(data)[30] <- "KLRG1"
colnames(data)[32] <- "PD1pos"
colnames(data)[33] <- "PD1_MFI"
colnames(data)[75] <- "Tbetpos"
colnames(data)[76] <- "Tbet_MFI"
colnames(data)[24] <- "CD38"
colnames(data)[25] <- "CD38_MFI"
colnames(data)[61] <- "Eomespos"
colnames(data)[79] <- "TEM"
colnames(data)[90] <- "TCM"
colnames(data)[27] <- "CD127_MFI"
colnames(data)[36] <- "MPEC"
colnames(data)[38] <- "SLEC"
colnames(data)[59] <- "CTLA4"
colnames(data)[60] <- "CTLA4_MFI"
colnames(data)[121] <- "CD127posPD1pos"
colnames(data)[34] <- "Tim3"
colnames(data)[123] <- "PD1CD38"
colnames(data)[133] <- "TPINT"
colnames(data)[which(colnames(data) == "Tbet+Eomes-")] <- "tbetpos_eomesneg"
colnames(data)[which(colnames(data) == "Tbet-Eomes+")] <- "tbetnet_eomespos"

data$pop <- paste0(data$isdex, "\n", data$DiseaseOutcome)

data_l120 = data %>% filter(DPI <= 120)
data_g120 = data %>% filter(DPI > 120)
data_nonvir <- subset.data.frame(data,data$VL == 0)
data_vir <- subset.data.frame(data,data$VL >0)


#function to plot  the box plots
plot_box <- function(data, marker, xaxis, colour_by) {
  # Find which comparisons aren't NA and plot them
  Comparisons <- combn(names(table(data[[xaxis]])), 2, simplify=FALSE)
  if (xaxis == "pop") Comparisons = Comparisons[c(-3,-4)] # remove these since we dont care about comparing tet+ chronincs to tet- clearers
  Filtered <- list()
  for (i in 1:length(Comparisons)) {
    res <- wilcox.test(data[data[[xaxis]] == Comparisons[[i]][1], marker], data[data[[xaxis]] == Comparisons[[i]][2], marker])
    if (res$p.value < 0.05) Filtered = c(Filtered, list(Comparisons[[i]]))
  }
  
  ggplot(data, aes_string(y=marker, x=xaxis, color = colour_by)) +
    geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
    geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
    scale_color_manual(values=c("#3ac948", "#5d0095")) +
    xlab(NULL) +
    ylab(paste(marker,"(%)")) +
    scale_y_continuous(breaks = seq(0, 100, 20)) +
    scale_x_discrete(labels = c("HCV\nspecific", "HCV\nspecific", "Total\nCD8", "Total\nCD8")) + 
    theme(axis.title.y = element_text(size = 20, face = "bold"),
          axis.text.x = element_text(size = 14, face = "bold"),
          axis.text.y = element_text(size = 10),
          legend.position = "none") +
    stat_compare_means(comparisons = Filtered, method = "wilcox.test", label = "p.signif")
}


data$ELISPOT_cat = ifelse(data$ELISPOT > 211, "High", "Low")
data$ELISPOT_cat_pop = paste0(data$ELISPOT_cat, "\n", data$DiseaseOutcome)

save_plot("Fig2d_early.pdf",
          ggpubr::ggarrange(
            plot_box(data_l120, "Exhausted", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["EX"]~"cells (%)"))),
            plot_box(data_l120, "TPINT", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["PINT"]~"cells (%)"))),
            plot_box(data_l120, "MemoryLike", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["ML"]~"cells (%)"))),
            plot_box(data_l120, "Memory", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["MEM"]~"cells (%)"))),
            plot_box(data_l120, "DoubleLow", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["EFF"]~"cells (%)"))),
            plot_box(data_l120, "Tbetpos", "pop", "DiseaseOutcome") + ylab(bquote(bold("T-bet"^"+"~"cells (%)"))),
            ncol = 3, nrow = 2),
          ncol = 3, # we're saving a grid plot of 2 columns
          nrow = 2, # and 2 rows
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)

save_plot("Fig2d_late.pdf",
          ggpubr::ggarrange(
            plot_box(data_g120, "Exhausted", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["EX"]~"cells (%)"))),
            plot_box(data_g120, "TPINT", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["PINT"]~"cells (%)"))),
            plot_box(data_g120, "MemoryLike", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["ML"]~"cells (%)"))),
            plot_box(data_g120, "Memory", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["MEM"]~"cells (%)"))),
            plot_box(data_g120, "DoubleLow", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["EFF"]~"cells (%)"))),
            plot_box(data_g120, "Tbetpos", "pop", "DiseaseOutcome") + ylab(bquote(bold("T-bet"^"+"~"cells (%)"))),
            ncol = 3, nrow = 2),
          ncol = 3, # we're saving a grid plot of 2 columns
          nrow = 2, # and 2 rows
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)


save_plot("Supp_fig_3c.pdf",
          ggpubr::ggarrange(
            plot_box(data_vir, "Exhausted", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["EX"]~"cells (%)"))),
            plot_box(data_vir, "TPINT", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["PINT"]~"cells (%)"))),
            plot_box(data_vir, "MemoryLike", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["ML"]~"cells (%)"))),
            plot_box(data_vir, "Memory", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["MEM"]~"cells (%)"))),
            plot_box(data_vir, "CD38", "pop", "DiseaseOutcome") + ylab(bquote(bold("CD38"^"+"~"cells (%)"))),
            plot_box(data_vir, "CD127", "pop", "DiseaseOutcome") + ylab(bquote(bold("CD127"^"+"~"cells (%)"))),
            plot_box(data_vir, "CTLA4", "pop", "DiseaseOutcome") + ylab(bquote(bold("CTLA4"^"+"~"cells (%)"))),
            plot_box(data_vir, "tbetpos_eomesneg", "pop", "DiseaseOutcome") + ylab(bquote(bold("T-bet"^"+"*"Eomes"^"-"~"cells (%)"))),
            plot_box(data_vir, "KLRG1", "pop", "DiseaseOutcome") + ylab(bquote(bold("KLRG1"^"+"~"cells (%)"))),
            plot_box(data_vir, "twoB4pos", "pop", "DiseaseOutcome") + ylab(bquote(bold("2B4"^"+"~"cells (%)"))),
            plot_box(data_vir, "PD1", "pop", "DiseaseOutcome") + ylab(bquote(bold("PD1"^"high/int"~"cells (%)"))),
            plot_box(data_vir, "CD160", "pop", "DiseaseOutcome") + ylab(bquote(bold("CD160"^"+"~"cells (%)"))),
            plot_box(data_vir, "DoubleLow", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"["EFF"]~"cells (%)"))),
            ncol = 4, nrow = 4),
          ncol = 4, # we're saving a grid plot of 2 columns
          nrow = 4, # and 2 rows
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)

save_plot("Supp_fig_3b.pdf",
          ggpubr::ggarrange(
            plot_box(data_l120, "CD38", "pop", "DiseaseOutcome") + ylab(bquote(bold("CD38"^"+"~"cells (%)"))),
            plot_box(data_l120, "CD127", "pop", "DiseaseOutcome") + ylab(bquote(bold("CD127"^"+"~"cells (%)"))),
            plot_box(data_l120, "CTLA4", "pop", "DiseaseOutcome") + ylab(bquote(bold("CTLA4"^"+"~"cells (%)"))),
            plot_box(data_l120, "tbetpos_eomesneg", "pop", "DiseaseOutcome") + ylab(bquote(bold("T-bet"^"+"*"Eomes"^"-"~"cells (%)"))),
            plot_box(data_l120, "KLRG1", "pop", "DiseaseOutcome") + ylab(bquote(bold("KLRG1"^"+"~"cells (%)"))),
            plot_box(data_l120, "twoB4pos", "pop", "DiseaseOutcome") + ylab(bquote(bold("2B4"^"+"~"cells (%)"))),
            plot_box(data_l120, "PD1", "pop", "DiseaseOutcome") + ylab(bquote(bold("PD1"^"high/int"~"cells (%)"))),
            plot_box(data_l120, "CD160", "pop", "DiseaseOutcome") + ylab(bquote(bold("CD160"^"+"~"cells (%)"))),
            plot_box(data_l120, "TCM", "pop", "DiseaseOutcome") + ylab(bquote(bold("T"[CM]~" cells (%)"))),
            ncol = 4, nrow = 3),
          ncol = 4, # we're saving a grid plot of 2 columns
          nrow = 3, # and 2 rows
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)




# MULTIVARIATE ANALYSIS 
TT<-subset(data, Epitope_Sub!="DEXNEGCD8")

res.aov <- TT %>% anova_test(DoubleLow ~  as.factor(GT_merge))
pwc <- TT %>% tukey_hsd(DoubleLow ~ GT_merge)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "GT_merge")
GT_TEF<- ggboxplot(TT, x = "GT_merge", y = "DoubleLow", facet.by = "DiseaseOutcome",color="GT_merge") +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    x="HCV Genotype", color=NULL, y=bquote(bold("T"[EFF]*" (%)")),
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 20, face = "bold"),
            axis.text.x = element_text(size = 20, face = "bold", angle = 90),
            axis.text.y = element_text(size = 20,face = "bold"))
  )+ rotate_x_text(45) 

#PINT
res.aov <- TT %>% anova_test(TPINT ~  GT_merge)
pwc <- TT %>% tukey_hsd(TPINT ~ GT_merge)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "GT_merge")
GT_TPINT<- ggboxplot(TT, x = "GT_merge", y = "TPINT", facet.by = "DiseaseOutcome",color="GT_merge") +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    x="HCV Genotype", color=NULL, y=bquote(bold("T"[PINT]*" (%)")),
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 20, face = "bold"),
            axis.text.x = element_text(size = 20, face = "bold", angle = 90),
            axis.text.y = element_text(size = 20,face = "bold"))
  )+ rotate_x_text(45) 

#EX
res.aov <- TT %>% anova_test(Exhausted ~  GT_merge)
pwc <- TT %>% tukey_hsd(Exhausted ~ GT_merge)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "GT_merge")
GT_EX<- ggboxplot(TT, x = "GT_merge", y = "Exhausted", facet.by = "DiseaseOutcome",color="GT_merge") +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    x="HCV Genotype", color=NULL, y=bquote(bold("T"[EX]*" (%)")),
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 20, face = "bold"),
            axis.text.x = element_text(size = 20, face = "bold", angle = 90),
            axis.text.y = element_text(size = 20,face = "bold"))
  )+ rotate_x_text(45) 

# MEM
res.aov <- TT %>% anova_test(Memory ~  GT_merge)
pwc <- TT %>% tukey_hsd(Memory ~ GT_merge)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "GT_merge")

GT_MEM<- ggboxplot(TT, x = "GT_merge", y = "Memory", facet.by = "DiseaseOutcome",color="GT_merge") +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    x="HCV Genotype", color=NULL, y=bquote(bold("T"[M]*" (%)")),
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 20, face = "bold"),
            axis.text.x = element_text(size = 20, face = "bold", angle = 90),
            axis.text.y = element_text(size = 20,face = "bold"))
  )+ rotate_x_text(45) 


res.aov <- TT %>% anova_test(MemoryLike ~  GT_merge)
pwc <- TT %>% tukey_hsd(MemoryLike ~ GT_merge)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "GT_merge")
GT_ML<- ggboxplot(TT, x = "GT_merge", y = "MemoryLike", facet.by = "DiseaseOutcome",color="GT_merge") +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    x="HCV Genotype", color=NULL, y=bquote(bold("T"[ML]*" (%)")),
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 20, face = "bold"),
            axis.text.x = element_text(size = 20, face = "bold", angle = 90),
            axis.text.y = element_text(size = 20,face = "bold"))
  )+ rotate_x_text(45) 


save_plot("Supp_fig4b.pdf",
          ggpubr::ggarrange(
            GT_TEF, GT_TPINT, GT_MEM, GT_ML, GT_EX,
            ncol = 1, nrow = 5),
          ncol = 1, # we're saving a grid plot of 2 columns
          nrow = 5, # and 2 rows
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)




### PLOT ANOVA by EPITOPE (Supp Fig S4a)

res.aov <- TT %>% anova_test(DoubleLow ~  Epitope)
pwc <- TT %>% tukey_hsd(DoubleLow ~ Epitope)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "Epitope")

DDEff<-ggplot(TT, aes(x = reorder(Epitope,Epitope), y = DoubleLow, color = DiseaseOutcome )) +
  geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
  theme_classic() + 
  scale_color_manual(labels = c("Chronics", "Clearers"), 
                     values = c("#3ac948", "#5d0095")) +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    y=bquote(bold("T"[EFF]*" (%)")), x="Epitope", color=NULL,
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 12, face = "bold"),
            axis.text.x = element_text(size = 12, face = "bold", angle = 90),
            axis.text.y = element_text(size = 12))
  )+ rotate_x_text(45) 


# TPINT
res.aov <- TT %>% anova_test(TPINT ~  Epitope)
pwc <- TT %>% tukey_hsd(TPINT ~ Epitope)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "Epitope")

DDTPINT<-ggplot(TT, aes(x = reorder(Epitope,Epitope), y = TPINT, color = DiseaseOutcome )) +
  geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
  theme_classic() + 
  scale_color_manual(labels = c("Chronics", "Clearers"), 
                     values = c("#3ac948", "#5d0095")) +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    y=bquote(bold("T"[PINT]*" (%)")), x="Epitope", color=NULL,
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 12, face = "bold"),
            axis.text.x = element_text(size = 12, face = "bold", angle = 90),
            axis.text.y = element_text(size = 12))
  )+ rotate_x_text(45) 



res.aov <- TT %>% anova_test(MemoryLike ~  Epitope)
pwc <- TT %>% tukey_hsd(MemoryLike ~ Epitope)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "Epitope")

DDTML<-ggplot(TT, aes(x = reorder(Epitope,Epitope), y = MemoryLike, color = DiseaseOutcome )) +
  geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
  theme_classic() + 
  scale_color_manual(labels = c("Chronics", "Clearers"), 
                     values = c("#3ac948", "#5d0095")) +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    y=bquote(bold("T"[ML]*" (%)")), x="Epitope", color=NULL,
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 12, face = "bold"),
            axis.text.x = element_text(size = 12, face = "bold", angle = 90),
            axis.text.y = element_text(size = 12))
  )+ rotate_x_text(45) 



# TMem
res.aov <- TT %>% anova_test(Memory ~  Epitope)
pwc <- TT %>% tukey_hsd(Memory ~ Epitope)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "Epitope")

DDTM<-ggplot(TT, aes(x = reorder(Epitope,Epitope), y = Memory, color = DiseaseOutcome )) +
  geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
  theme_classic() + 
  scale_color_manual(labels = c("Chronics", "Clearers"), 
                     values = c("#3ac948", "#5d0095")) +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    y=bquote(bold("T"[M]*" (%)")), x="Epitope", color=NULL,
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 12, face = "bold"),
            axis.text.x = element_text(size = 12, face = "bold", angle = 90),
            axis.text.y = element_text(size = 12))
  )+ rotate_x_text(45) 


# T EX
res.aov <- TT %>% anova_test(Exhausted ~  Epitope)
pwc <- TT %>% tukey_hsd(Exhausted ~ Epitope)
# Visualization: box plots with p-values
pwc <- pwc %>% add_xy_position(x = "Epitope")

DDTEX<-ggplot(TT, aes(x = reorder(Epitope,Epitope), y = Exhausted, color = DiseaseOutcome )) +
  geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
  theme_classic() + 
  scale_color_manual(labels = c("Chronics", "Clearers"), 
                     values = c("#3ac948", "#5d0095")) +
  stat_pvalue_manual(pwc, hide.ns = TRUE) +
  labs(
    y=bquote(bold("T"[EX]*" (%)")), x="Epitope", color=NULL,
    subtitle = get_test_label(res.aov, detailed = TRUE),
    caption = get_pwc_label(pwc)+
      theme(legend.position = "top",
            axis.title.y = element_text(size = 12, face = "bold"),
            axis.text.x = element_text(size = 12, face = "bold", angle = 90),
            axis.text.y = element_text(size = 12))
  )+ rotate_x_text(45) 




save_plot("Supp_fig4a.pdf",
          ggpubr::ggarrange(DDEff, DDTPINT, DDTML, DDTM, DDTEX,
                       ncol = 1, nrow = 5),
          ncol = 1, # we're saving a grid plot of 2 columns
          nrow = 5, # and 2 rows
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)



ch = data[data$pop == "HCV-specific\n(Chronics)",]
ch = rbind(data.frame(type="Exhausted", val=ch$Exhausted),
           data.frame(type="PD1int\nCD127low", val=ch$TPINT),
           data.frame(type="Memory-like", val=ch$MemoryLike),
           data.frame(type="Memory", val=ch$Memory),
           data.frame(type="PD1low\nCD127low", val=ch$DoubleLow))
ch$type = factor(ch$type, levels = c("Exhausted", "PD1int\nCD127low", "Memory-like", "Memory", "PD1low\nCD127low"))
cl = data[data$pop == "HCV-specific\n(Clearers)",]
cl = rbind(data.frame(type="Exhausted", val=cl$Exhausted),
           data.frame(type="PD1int\nCD127low", val=cl$TPINT),
           data.frame(type="Memory-like", val=cl$MemoryLike),
           data.frame(type="Memory", val=cl$Memory),
           data.frame(type="PD1low\nCD127low", val=cl$DoubleLow))
cl$type=factor(cl$type, levels = c("Exhausted", "PD1int\nCD127low", "Memory-like", "Memory", "PD1low\nCD127low"))


save_plot("Fig2c_boxplot_phenotype_comparison.pdf",
          egg::ggarrange(ggplot(ch, aes(type, val)) +
                           geom_boxplot(color = "#3ac948", outlier.shape = NA, size = 1) +
                           theme_classic() +
                           geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
                           xlab("CH Phenotype (HCV-specific)") +
                           ylab("Proportion (%)") +
                           scale_x_discrete(labels = c(bquote(bold(T["EX"])), bquote(bold(T["PINT"])), bquote(bold(T["ML"])), bquote(bold(T["MEM"])), bquote(bold(T["EFF"])))) +
                           scale_y_continuous(breaks = seq(0, 100, 20)) +
                           theme(axis.title = element_text(size = 16, face = "bold"),
                                 axis.text.x = element_text(size = 14, face = "bold"),
                                 axis.text.y = element_text(size = 11),
                                 legend.position = "none") +
                           stat_compare_means(comparisons = list(c(1,2), c(1,3), c(1,4),c(2,3),c(2,4),c(3,4), c(1,5), c(3,5), c(4,5)), method = "wilcox.test", label = "p.signif", hide.ns = T),
                         ggplot(cl, aes(type, val)) +
                           geom_boxplot(color = "#5d0095", outlier.shape = NA, size = 1) +
                           theme_classic() +
                           geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
                           xlab("CL Phenotype (HCV-specific)") +
                           ylab("Proportion (%)") +
                           scale_x_discrete(labels = c(bquote(bold(T["EX"])), bquote(bold(T["PINT"])), bquote(bold(T["ML"])), bquote(bold(T["MEM"])), bquote(bold(T["EFF"])))) +
                           scale_y_continuous(breaks = seq(0, 100, 20)) +
                           theme(axis.title = element_text(size = 16, face = "bold"),
                                 axis.text.x = element_text(size = 14, face = "bold"),
                                 axis.text.y = element_text(size = 11),
                                 legend.position = "none") +
                           stat_compare_means(comparisons = list(c(1,2), c(1,3),c(2,4),c(3,4),c(2,5),c(4,5)), method = "wilcox.test", label = "p.signif", hide.ns = T),
                         ncol = 2, nrow =1),
          ncol = 2, nrow = 1,
          base_aspect_ratio = 1.25)
