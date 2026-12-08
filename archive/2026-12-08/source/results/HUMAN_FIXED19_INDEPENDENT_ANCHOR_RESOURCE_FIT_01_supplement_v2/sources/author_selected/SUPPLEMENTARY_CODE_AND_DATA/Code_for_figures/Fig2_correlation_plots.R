library(openxlsx)
library(scales)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(ggpubr)
library(gtools)
library(data.table)
setwd("~/Documents/Jerome/Kirby/HCV")

# import data
file <- openxlsx::read.xlsx("FullDataAnalysisPlan_June2022.xlsx", sheet = 1)

# process data
data <- subset(file, file$Epitope != "DEXNEGCD8")
data <- subset(data, data$DPI > 0)
data <- subset(data, data$ELISPOT >= 20)


#rename columns as required
colnames(data)[26] <- "OLDCD127"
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
colnames(data)[102] <- "TEMRA"
colnames(data)[27] <- "CD127_MFI"
colnames(data)[36] <- "MPEC"
colnames(data)[38] <- "SLEC"
colnames(data)[59] <- "CTLA4"
colnames(data)[60] <- "CTLA4_MFI"
colnames(data)[121] <- "CD127posPD1pos"
colnames(data)[108] <- "PD1CTLA4"
colnames(data)[34] <- "Tim3"
colnames(data)[125] <- "CD127CD160"
colnames(data)[57] <- "CD27"
colnames(data)[58] <- "CD27_MFI"
colnames(data)[47] <- "CD160_2B4"
colnames(data)[86] <- "PD1TEM"
colnames(data)[109] <- "CTLA4KLRG1"
colnames(data)[49] <- "KLRG1_2bright"
colnames(data)[52] <- "PD1bright"
colnames(data)[53] <- "PD1int"

colnames(data)[which(colnames(data) == "Tbet+Eomes-")] <- "tbetpos_eomesneg"
colnames(data)[which(colnames(data) == "Tbet-Eomes+")] <- "tbetnet_eomespos"
colnames(data)[which(colnames(data) == "PD1+CD38+")] <- "PD1pos_CD38pos"

plot_corr = function(data, marker, xaxis, ylb) {
  if (xaxis == "ELISPOT") {
    # statistical significance values for chronics
    ch = subset(data, DiseaseOutcome == "Ch")
    ch_r2 <- signif(summary(lm(ch[,marker]~log10(ch[[xaxis]] + 1)))$adj.r.squared, 2)
    ch_pv <- paste0(gsub("[^*]", "", stars.pval(signif(summary(lm(ch[,marker]~log10(ch[[xaxis]] + 1)))$coefficients[2,4], 3))[1]), ")")
    
    # statistical significance values for clearers
    cl = subset(data, DiseaseOutcome == "Cl")
    cl_r2 <- signif(summary(lm(cl[,marker]~log10(cl[[xaxis]] + 1)))$adj.r.squared, 2)
    cl_pv <- paste0(gsub("[^*]", "", stars.pval(signif(summary(lm(cl[,marker]~log10(cl[[xaxis]] + 1)))$coefficients[2,4], 3))[1]), ")")
    
    print(c(
      signif(summary(lm(ch[,marker]~log10(ch[[xaxis]] + 1)))$coefficients[2,4], 3),
      signif(summary(lm(cl[,marker]~log10(cl[[xaxis]] + 1)))$coefficients[2,4], 3)
    ))
  } else {
    # statistical significance values for chronics
    ch = subset(data, DiseaseOutcome == "Ch")
    ch_r2 <- signif(summary(lm(ch[,marker]~ch[[xaxis]]))$adj.r.squared, 2)
    ch_pv <- paste0(gsub("[^*]", "", stars.pval(signif(summary(lm(ch[,marker]~ch[[xaxis]]))$coefficients[2,4], 3))[1]), ")")
    
    # statistical significance values for clearers
    cl = subset(data, DiseaseOutcome == "Cl")
    cl_r2 <- signif(summary(lm(cl[,marker]~cl[[xaxis]]))$adj.r.squared, 2)
    cl_pv <- paste0(gsub("[^*]", "", stars.pval(signif(summary(lm(cl[,marker]~cl[[xaxis]]))$coefficients[2,4], 3))[1]), ")")
    
    print(c(
      signif(summary(lm(ch[,marker]~ch[[xaxis]]))$coefficients[2,4], 3),
      signif(summary(lm(cl[,marker]~cl[[xaxis]]))$coefficients[2,4], 3)
    ))
  }
  
  
  # labels for the legend
  ch_label <- bquote("Ch (R"^2*" = "*.(ch_r2)*.(ch_pv))
  cl_label <- bquote("Cl (R"^2*" = "*.(cl_r2)*.(cl_pv))
  
  data$linetype = "solid"
  data[data$DiseaseOutcome == "Ch", "linetype"] = ifelse(ch_pv %like% "[*]", "solid", "dashed")
  data[data$DiseaseOutcome == "Cl", "linetype"] = ifelse(cl_pv %like% "[*]", "solid", "dashed")
  
  # Do the plot
  p = ggplot(data, aes_string(y=marker, x=xaxis)) + 
    geom_point(aes(color=DiseaseOutcome), size = 2, alpha = 0.7) +
    scale_linetype_identity() +
    geom_smooth(aes(color=DiseaseOutcome, linetype=linetype), method=lm, se=FALSE, fullrange=TRUE) +
    theme_bw() + 
    scale_color_manual(labels = c(ch_label, cl_label), 
                       values = c("#3ac948", "#5d0095")) +
    scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0,100)) +
    ylab(ylb) +
    scale_fill_manual(values = c("#3ac948", "#5d0095")) +
    theme(legend.position = "top",
          legend.title=element_blank(),
          legend.text = element_text(size = 13, face = "bold"),
          legend.key.size = unit(2, "line"),
          legend.background=element_blank(),
          axis.title.y = element_text(size = 18, face = "bold"),
          axis.title.x = element_text(size = 16, face = "bold"),
          axis.text = element_text(size = 12))
  
  # scale_x_discrete(labels = c("HCV\nspecific", "HCV\nspecific", "Total\nCD8", "Total\nCD8"))
  
  if (xaxis == "DPI") p = p + xlab(bquote(bold("Days post-infection")))
  if (xaxis == "ELISPOT") p = p + xlab(bquote(bold("IFN-"*gamma~"ELISpot (SFU/10"^6~"PBMC)"))) + scale_x_log10(breaks = trans_breaks("log10", function(x) 10^x, c(2))) + annotation_logticks(sides = "b")
  return(p)
}


# Corr DexNum vs ELISPOT
save_plot("FigS2a.pdf", 
plot = ggplot(data, aes(y=ELISPOT, x=DexNum))  +
  geom_point(aes(color=DiseaseOutcome), size = 2, alpha = 0.7) +
  geom_smooth(aes(color=DiseaseOutcome),method=lm, se=FALSE, fullrange=TRUE) +
  geom_abline(slope=1, intercept=0,linetype = 2)+
  theme_bw() +
  scale_color_manual(labels = c("Chronics", "Clearers"),
                     values = c("#3ac948", "#5d0095")) +
  scale_x_log10(name = "% Dextramer+(million PBMC)", limits = c(4,10000),
                breaks = trans_breaks("log10", function(x) 10^x, c(3)),
                labels = scales::trans_format("log10", scales::math_format(10^.x)))+
  scale_y_log10(name = bquote(bold("IFN-"*gamma*"ELISpot (SFU/million PBMC)")),limits = c(4,10000),
                breaks = trans_breaks("log10", function(x) 10^x, c(3)),
                labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_fill_manual(values = c("#3ac948", "#5d0095")) + annotation_logticks() +
  theme(legend.position = "top",
        legend.title=element_blank(),
        legend.text = element_text(size = 12, face = "bold"),
        legend.key.size = unit(2, "line"),
        legend.background=element_blank(),
        axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 14),
        axis.title.y = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(size = 14, face = "bold"),
        axis.text.y = element_text(size = 14, face = "bold")),
base_aspect_ratio = 1.25)

save_plot("Fig2_corrplot_DPI_port.pdf", 
          ggpubr::ggarrange(
            # DPI PLOTS
            plot_corr(data, "Exhausted", "DPI", bquote(bold("T"["EX"]~"cells (%)"))),
            plot_corr(data, "PD1intCD127lo", "DPI", bquote(bold("T"["PINT"]~"cells (%)"))),
            plot_corr(data, "MemoryLike", "DPI", bquote(bold("T"["ML"]~"cells (%)"))),
            plot_corr(data, "Tbetpos", "DPI", bquote(bold("T-bet"^"+"*" cells (%)"))),
            plot_corr(data, "DoubleLow", "DPI", bquote(bold("T"["EFF"]~"cells (%)"))),
            plot_corr(data, "CD38", "DPI", bquote(bold("CD38"^"+"*" cells (%)"))),
            ncol = 2, nrow = 3),
          ncol = 2,  nrow = 3,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)


save_plot("FigS1_ExhaustedMarkers_DPI.pdf", 
          ggpubr::ggarrange(
            plot_corr(data, "twoB4pos", "DPI", bquote(bold("2B4"^"+"*" cells (%)"))),
            plot_corr(data, "CD160", "DPI", bquote(bold("CD160"^"+"*" cells (%)"))),
            plot_corr(data, "KLRG1", "DPI", bquote(bold("KLRG1"^"+"*" cells (%)"))),
            plot_corr(data, "Tim3", "DPI", bquote(bold("Tim-3"^"+"*" cells (%)"))),
            plot_corr(data, "PD1", "DPI", bquote(bold("PD1"^"high/int"*" cells (%)"))),
            plot_corr(data, "CD160_2B4", "DPI", bquote(bold("CD160"^"+"*"2B4"^"+"*"cells (%)"))),
            ncol = 3, nrow = 2),
          ncol = 3,nrow = 2,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)

save_plot("FigS1_MemoryEffectorMarkers_DPI.pdf", 
          ggpubr::ggarrange(
            plot_corr(data, "DoubleLow", "DPI", bquote(bold("T"["EFF"]~"cells (%)"))),
            plot_corr(data, "Memory", "DPI", bquote(bold("memory cells (%)"))),
            plot_corr(data, "TCM", "DPI", bquote(bold("T"["cm"]*" cells (%)"))),
            plot_corr(data, "TEM", "DPI", bquote(bold("T"["em"]*" cells (%)"))),
            plot_corr(data, "TEMRA", "DPI", bquote(bold("T"["emra"]*" cells (%)"))),
            plot_corr(data, "CD127", "DPI", bquote(bold("CD127"^"high"*" cells (%)"))),
            plot_corr(data, "SLEC", "DPI", bquote(bold("SLEC cells (%)"))),
            plot_corr(data, "MPEC", "DPI", bquote(bold("MPEC cells (%)"))),
            ncol = 4, nrow = 2),
          ncol = 4,nrow = 2,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)


save_plot("FigS1_MemoryEffectorMarkers2_DPI.pdf", 
          ggpubr::ggarrange(
            plot_corr(data, "PD1pos_CD38pos", "DPI", bquote(bold("PD-1"^"+"*"CD38"^"+"*" cells (%)"))),
            plot_corr(data, "Eomespos", "DPI", bquote(bold("Eomes"^"+"*" cells (%)"))),
            plot_corr(data, "CTLA4", "DPI", bquote(bold("CTLA4"^"+"*" cells (%)"))),
            plot_corr(data, "CD27", "DPI", bquote(bold("CD27"^"+"*" cells (%)"))),
            plot_corr(data, "tbetpos_eomesneg", "DPI", bquote(bold("T-bet"^"+"*"Eomes"^"-"*" cells (%)"))),
            plot_corr(data, "tbetnet_eomespos", "DPI", bquote(bold("T-bet"^"-"*"Eomes"^"+"*" cells (%)"))),
            plot_corr(data, "PD1TEM", "DPI", bquote(bold("PD-1"^"+"*"T"["em"]*"cells (%)"))),
            plot_corr(data, "CD127CD160", "DPI", bquote(bold("CD127CD160"^"+"*" cells (%)"))),
            ncol = 4, nrow = 2),
          ncol = 4,nrow = 2,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)

save_plot("Fig2_corrplot_ELISPOT.pdf", 
          ggpubr::ggarrange(
            # ELISPOT PLOTS
            plot_corr(data, "Exhausted", "ELISPOT", bquote(bold("T"["EX"]~"cells (%)"))),
            plot_corr(data, "PD1intCD127lo", "ELISPOT", bquote(bold("T"["PINT"]~"cells (%)"))),
            plot_corr(data, "MemoryLike", "ELISPOT", bquote(bold("T"["ML"]~"cells (%)"))),
            plot_corr(data, "DoubleLow", "ELISPOT", bquote(bold("T"["EFF"]~"cells (%)"))),
            plot_corr(data, "CD38", "ELISPOT", bquote(bold("CD38"^"+"*" cells (%)"))),
            plot_corr(data, "Tbetpos", "ELISPOT", bquote(bold("T-bet"^"+"*" cells (%)"))),
            ncol = 3, nrow = 2),
          ncol = 3,
          nrow = 2,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)

save_plot("Fig2_corrplot_ELISPOT_port.pdf", 
          ggpubr::ggarrange(
            # ELISPOT PLOTS
            plot_corr(data, "Exhausted", "ELISPOT", bquote(bold("T"["EX"]~"cells (%)"))),
            plot_corr(data, "PD1intCD127lo", "ELISPOT", bquote(bold("T"["PINT"]~"cells (%)"))),
            plot_corr(data, "MemoryLike", "ELISPOT", bquote(bold("T"["ML"]~"cells (%)"))),
            plot_corr(data, "DoubleLow", "ELISPOT", bquote(bold("T"["EFF"]~"cells (%)"))),
            plot_corr(data, "CD38", "ELISPOT", bquote(bold("CD38"^"+"*" cells (%)"))),
            plot_corr(data, "Tbetpos", "ELISPOT", bquote(bold("T-bet"^"+"*" cells (%)"))),
            ncol = 2, nrow = 3),
          ncol = 2,
          nrow = 3,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)


save_plot("FigS1_ExhaustedMarkers_ELISPOT.pdf", 
          ggpubr::ggarrange(
            plot_corr(data, "twoB4pos", "ELISPOT", bquote(bold("2B4"^"+"*" cells (%)"))),
            plot_corr(data, "CD160", "ELISPOT", bquote(bold("CD160"^"+"*" cells (%)"))),
            plot_corr(data, "KLRG1", "ELISPOT", bquote(bold("KLRG1"^"+"*" cells (%)"))),
            plot_corr(data, "Tim3", "ELISPOT", bquote(bold("Tim-3"^"+"*" cells (%)"))),
            plot_corr(data, "PD1", "ELISPOT", bquote(bold("PD1"^"high/int"*" cells (%)"))),
            plot_corr(data, "CD160_2B4", "ELISPOT", bquote(bold("CD160"^"+"*"2B4"^"+"*"cells (%)"))),
            ncol = 3, nrow = 2),
          ncol = 3,nrow = 2,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)


save_plot("FigS1_MemoryEffectorMarkers_ELISPOT.pdf", 
          ggpubr::ggarrange(
            plot_corr(data, "DoubleLow", "ELISPOT", bquote(bold("T"["EFF"]~"cells (%)"))),
            plot_corr(data, "Memory", "ELISPOT", bquote(bold("memory cells (%)"))),
            plot_corr(data, "TCM", "ELISPOT", bquote(bold("T"["cm"]*" cells (%)"))),
            plot_corr(data, "TEM", "ELISPOT", bquote(bold("T"["em"]*" cells (%)"))),
            plot_corr(data, "TEMRA", "ELISPOT", bquote(bold("T"["emra"]*" cells (%)"))),
            plot_corr(data, "CD127", "ELISPOT", bquote(bold("CD127"^"high"*" cells (%)"))),
            plot_corr(data, "SLEC", "ELISPOT", bquote(bold("SLEC cells (%)"))),
            plot_corr(data, "MPEC", "ELISPOT", bquote(bold("MPEC cells (%)"))),
            ncol = 4, nrow = 2),
          ncol = 4,nrow = 2,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)


save_plot("FigS1_MemoryEffectorMarkers2_ELISPOT.pdf", 
          ggpubr::ggarrange(
            plot_corr(data, "PD1pos_CD38pos", "ELISPOT", bquote(bold("PD-1"^"+"*"CD38"^"+"*" cells (%)"))),
            plot_corr(data, "Eomespos", "ELISPOT", bquote(bold("Eomes"^"+"*" cells (%)"))),
            plot_corr(data, "CTLA4", "ELISPOT", bquote(bold("CTLA4"^"+"*" cells (%)"))),
            plot_corr(data, "CD27", "ELISPOT", bquote(bold("CD27"^"+"*" cells (%)"))),
            plot_corr(data, "tbetpos_eomesneg", "ELISPOT", bquote(bold("T-bet"^"+"*"Eomes"^"-"*" cells (%)"))),
            plot_corr(data, "tbetnet_eomespos", "ELISPOT", bquote(bold("T-bet"^"-"*"Eomes"^"+"*" cells (%)"))),
            plot_corr(data, "PD1TEM", "ELISPOT", bquote(bold("PD-1"^"+"*"T"["em"]*"cells (%)"))),
            plot_corr(data, "CD127CD160", "ELISPOT", bquote(bold("CD127CD160"^"+"*" cells (%)"))),
            ncol = 4, nrow = 2),
          ncol = 4,nrow = 2,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)