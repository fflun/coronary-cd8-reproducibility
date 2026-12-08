library(openxlsx)
library(scales)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(ggpubr)
library(gtools)
library(data.table)
library(gtools)

setwd("~/Documents/Jerome/Kirby/HCV")

# import data
file <- read.xlsx("FullDataAnalysisPlan_June2022.xlsx",sheet=1,startRow = 1, skipEmptyRows = FALSE)#, cols=c(1:7))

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

data_l180 <- subset.data.frame(data,data$DPI <= 180)
data_g180 <- subset.data.frame(data,data$DPI > 180)
data_l120 <- subset.data.frame(data,data$DPI <= 120)
data_g120 <- subset.data.frame(data,data$DPI > 120)


plot_corr = function(data, marker, xaxis, ylb) {
  # statistical significance values for chronics
  ch = subset(data, DiseaseOutcome == "Ch")
  ch_r2 <- signif(summary(lm(ch[,marker]~log10(ch[[xaxis]] + 1)))$adj.r.squared, 2)
  ch_pv <- paste0(gsub("[^*]", "", stars.pval(signif(summary(lm(ch[,marker]~log10(ch[[xaxis]] + 1)))$coefficients[2,4], 3))[1]), ")")
  
  # statistical significance values for clearers
  cl = subset(data, DiseaseOutcome == "Cl")
  cl_r2 <- signif(summary(lm(cl[,marker]~log10(cl[[xaxis]] + 1)))$adj.r.squared, 2)
  cl_pv <- paste0(gsub("[^*]", "", stars.pval(signif(summary(lm(cl[,marker]~log10(cl[[xaxis]] + 1)))$coefficients[2,4], 3))[1]), ")")
  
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
   # geom_line(aes(color=Epitope, linetype=linetype)) +
    geom_smooth(aes(color=DiseaseOutcome, linetype=linetype), method=lm, se=FALSE, fullrange=TRUE) +
    theme_classic() + 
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
          axis.title = element_text(size = 12, face = "bold"),
          axis.text = element_text(size = 12))
  
  if (xaxis == "DPI") p = p + xlab(bquote(bold("Days post-infection")))
  if (xaxis == "ELISPOT") p = p + xlab(bquote(bold("IFN-"*gamma~"ELISpot (SFU/10"^6~"PBMC)"))) + scale_x_log10(breaks = trans_breaks("log10", function(x) 10^x, c(2))) + annotation_logticks(sides = "b")
  return(p)
}
# 
# ct = function(marker, xaxis) {
#    print(cor.test(data[data$DiseaseOutcome == "Ch", marker], data[data$DiseaseOutcome == "Ch", xaxis], method = "pearson")[c("p.value", "estimate")])
#    print(cor.test(data[data$DiseaseOutcome == "Cl", marker], data[data$DiseaseOutcome == "Cl", xaxis])[c("p.value", "estimate")])
#  }
# 
# ct("Exhausted", "DPI")
# 

#### PLOT PER EPITOPE WITH >6 symbols. 
markername="TPINT"
ConnTPINT <- ggplot(data, aes(x = DPI, y = TPINT, group = as.factor(Epitope_Sub), color = as.factor(Epitope_Sub), shape = as.factor(Epitope_Sub))) +
  scale_shape_manual(values=1:length(as.factor(data$Epitope_Sub))) +
  geom_point(size=3) +
  geom_line() +
  theme_classic() +
  scale_y_continuous(name = paste(markername),   breaks = seq(0, 100, 20), limits = c(0,100)) +
  ylab(bquote(bold("T"["PINT"]~" (%)"))) +
  xlab("Days post-infection (DPI)") +
  theme(legend.position = "top",
        legend.title=element_blank(),
        legend.text = element_text(size = 7, face = "bold"),
        legend.key.size = unit(2, "line"),
        legend.background=element_blank(),
        axis.title = element_text(size = 7, face = "bold"),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(size = 12, angle = 0, hjust = .5, vjust = .5, face = "bold"),
        axis.text.y = element_text( size = 12, angle = 0, hjust = 1, vjust = 0, face = "bold"),  
        axis.title.x = element_text( size = 12, angle = 0, hjust = .5, vjust = 0, face = "bold"),
        axis.title.y = element_text(size = 12, angle = 90, hjust = .5, vjust = .5, face = "bold"))



markername="TML"
ConnTML <- ggplot(data, aes(x = DPI, y = MemoryLike, group = as.factor(Epitope_Sub), color = as.factor(Epitope_Sub), shape = as.factor(Epitope_Sub))) +
  scale_shape_manual(values=1:length(as.factor(data$Epitope_Sub))) +
  geom_point(size=3) +
  geom_line() +
  theme_classic() +
  scale_y_continuous(name = paste(markername),   breaks = seq(0, 100, 20), limits = c(0,100)) +
  ylab(bquote(bold("T"["ML"]~" (%)"))) +
  xlab("Days post-infection (DPI)") +
  theme(legend.position = "top",
        legend.title=element_blank(),
        legend.text = element_text(size = 7, face = "bold"),
        legend.key.size = unit(2, "line"),
        legend.background=element_blank(),
        axis.title = element_text(size = 7, face = "bold"),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(size = 12, angle = 0, hjust = .5, vjust = .5, face = "bold"),
        axis.text.y = element_text( size = 12, angle = 0, hjust = 1, vjust = 0, face = "bold"),  
        axis.title.x = element_text( size = 12, angle = 0, hjust = .5, vjust = 0, face = "bold"),
        axis.title.y = element_text(size = 12, angle = 90, hjust = .5, vjust = .5, face = "bold"))

markername="TM"
ConnTM <- ggplot(data, aes(x = DPI, y = Memory, group = as.factor(Epitope_Sub), color = as.factor(Epitope_Sub), shape = as.factor(Epitope_Sub))) +
  scale_shape_manual(values=1:length(as.factor(data$Epitope_Sub))) +
  geom_point(size=3) +
  geom_line() +
  theme_classic() +
  scale_y_continuous(name = paste(markername),   breaks = seq(0, 100, 20), limits = c(0,100)) +
  ylab(bquote(bold("T"["MEM"]~" (%)"))) +
  xlab("Days post-infection (DPI)") +
  theme(legend.position = "top",
        legend.title=element_blank(),
        legend.text = element_text(size = 7, face = "bold"),
        legend.key.size = unit(2, "line"),
        legend.background=element_blank(),
        axis.title = element_text(size = 7, face = "bold"),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(size = 12, angle = 0, hjust = .5, vjust = .5, face = "bold"),
        axis.text.y = element_text( size = 12, angle = 0, hjust = 1, vjust = 0, face = "bold"),  
        axis.title.x = element_text( size = 12, angle = 0, hjust = .5, vjust = 0, face = "bold"),
        axis.title.y = element_text(size = 12, angle = 90, hjust = .5, vjust = .5, face = "bold"))


markername="TEX"
ConnTEX <- ggplot(data, aes(x = DPI, y = Exhausted, group = as.factor(Epitope_Sub), color = as.factor(Epitope_Sub), shape = as.factor(Epitope_Sub))) +
  scale_shape_manual(values=1:length(as.factor(data$Epitope_Sub))) +
  geom_point(size=3) +
  geom_line() +
  theme_classic() +
  scale_y_continuous(name = paste(markername),   breaks = seq(0, 100, 20), limits = c(0,100)) +
  ylab(bquote(bold("T"["EX"]~" (%)"))) +
  xlab("Days post-infection (DPI)") +
  theme(legend.position = "top",
        legend.title=element_blank(),
        legend.text = element_text(size = 7, face = "bold"),
        legend.key.size = unit(2, "line"),
        legend.background=element_blank(),
        axis.title = element_text(size = 7, face = "bold"),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(size = 12, angle = 0, hjust = .5, vjust = .5, face = "bold"),
        axis.text.y = element_text( size = 12, angle = 0, hjust = 1, vjust = 0, face = "bold"),  
        axis.title.x = element_text( size = 12, angle = 0, hjust = .5, vjust = 0, face = "bold"),
        axis.title.y = element_text(size = 12, angle = 90, hjust = .5, vjust = .5, face = "bold"))

markername="Teff"
ConnTEFF <- ggplot(data, aes(x = DPI, y = DoubleLow, group = as.factor(Epitope_Sub), color = as.factor(Epitope_Sub), shape = as.factor(Epitope_Sub))) +
  scale_shape_manual(values=1:length(as.factor(data$Epitope_Sub))) +
  geom_point(size=3) +
  geom_line() +
  theme_classic() +
  scale_y_continuous(name = paste(markername),   breaks = seq(0, 100, 20), limits = c(0,100)) +
  ylab(bquote(bold("T"["EFF"]~" (%)"))) +
  xlab("Days post-infection (DPI)") +
  theme(legend.position = "top",
        legend.title=element_blank(),
        legend.text = element_text(size = 7, face = "bold"),
        legend.key.size = unit(2, "line"),
        legend.background=element_blank(),
        axis.title = element_text(size = 7, face = "bold"),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(size = 12, angle = 0, hjust = .5, vjust = .5, face = "bold"),
        axis.text.y = element_text( size = 12, angle = 0, hjust = 1, vjust = 0, face = "bold"),  
        axis.title.x = element_text( size = 12, angle = 0, hjust = .5, vjust = 0, face = "bold"),
        axis.title.y = element_text(size = 12, angle = 90, hjust = .5, vjust = .5, face = "bold"))


markername="CD160"
ConnCD160 <- ggplot(data, aes(x = DPI, y = CD160, group = as.factor(Epitope_Sub), color = as.factor(Epitope_Sub), shape = as.factor(Epitope_Sub))) +
  # ggplot(data, aes(x = "DPI", y = "MemoryLike", group = as.factor(data$Epitope_Sub), color = as.factor(data$Epitope_Sub), shape = as.factor(data$Epitope_Sub))) +
  scale_shape_manual(values=1:length(as.factor(data$Epitope_Sub))) +
  geom_point(size=3) +
  geom_line() +
  theme_classic() +
  scale_y_continuous(name = paste(markername),   breaks = seq(0, 100, 20), limits = c(0,100)) +
  ylab(bquote(bold("CD160 (%)"))) +
  xlab("Days post-infection (DPI)") +
  theme(legend.position = "top",
        legend.title=element_blank(),
        legend.text = element_text(size = 7, face = "bold"),
        legend.key.size = unit(2, "line"),
        legend.background=element_blank(),
        axis.title = element_text(size = 7, face = "bold"),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(size = 12, angle = 0, hjust = .5, vjust = .5, face = "bold"),
        axis.text.y = element_text( size = 12, angle = 0, hjust = 1, vjust = 0, face = "bold"),  
        axis.title.x = element_text( size = 12, angle = 0, hjust = .5, vjust = 0, face = "bold"),
        axis.title.y = element_text(size = 12, angle = 90, hjust = .5, vjust = .5, face = "bold"))

save_plot("Connected_Tcellsubsets.pdf", 
          ggarrange(
            ConnTEFF, ConnTEX, ConnTM, ConnTML, ConnTPINT, ConnCD160,
                ncol = 2, nrow = 3, common.legend = TRUE),
          ncol = 2,
          nrow = 3,
          # each individual subplot should have an aspect ratio of 1.3
          base_aspect_ratio = 1.25)

