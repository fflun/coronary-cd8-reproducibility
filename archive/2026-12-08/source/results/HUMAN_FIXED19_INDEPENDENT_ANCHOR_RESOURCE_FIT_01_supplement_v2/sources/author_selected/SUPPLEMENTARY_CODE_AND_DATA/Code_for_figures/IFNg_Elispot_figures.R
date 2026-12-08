library(openxlsx)
library(scales)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(ggpubr)
library(dplyr)

data_path = "~/Documents/Jerome/Kirby/HCV"
colours_list = c(brewer.pal(9, "Set1"),
                 brewer.pal(12, "Set3"))
setwd(data_path)

# import data
file <- read.xlsx("Elispot_Data_Final.xlsx",sheet=1,startRow = 1,cols = c(1:26), skipEmptyRows = FALSE)   #, cols=c(1:7))
# process data
data <- subset(file, file$EPITOPE != "DEXNEGCD8")
data <- subset(data, data$DPI > 0)
data <- subset(data, data$ELISPOT >= 20)
data$Disease_Outcome <- gsub("Ch","Chronics",data$Disease_Outcome)
data$Disease_Outcome <- gsub("Cl","Clearers",data$Disease_Outcome)
data$EPITOPEHLA <- paste(paste(data$EPITOPE, "_", data$HLA_EPITOPE))

#### PLOTS
fig1g<-ggplot(data, aes(x = reorder(EPITOPE,ELISPOT), y = ELISPOT, color = Disease_Outcome )) +
  geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
  scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x, c(2))) + 
  annotation_logticks(sides = "l") +
  theme_classic() + 
  scale_color_manual(labels = c("CH", "CL"), 
                     values = c("#3ac948", "#5d0095")) +
  theme(legend.position = "top",
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(size = 12, face = "bold", angle = 90),
        axis.text.y = element_text(size = 12)) +
  labs(x="Epitope",y=bquote(bold("IFN-"*gamma~"ELISpot (SFU/million PBMC)")))

supp_fig1d<-ggplot(data, aes(x = reorder(Study.ID,ELISPOT), y = ELISPOT, color=Disease_Outcome)) +
  geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2), color='black') +
  scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x, c(2))) +
  scale_color_manual(labels = c("Chronics", "Clearers"), 
                     values = c("#3ac948", "#5d0095")) +
  annotation_logticks(sides = "l") +
  theme(legend.position = "top",
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(size = 12, face = "bold", angle = 90, hjust=1, vjust=0),
        axis.text.y = element_text(size = 12)) +
  labs(x="Population",y=bquote(bold("IFN-"*gamma~"ELISpot (SFU/million PBMC)")), color=NULL)

supp_fig1c<-ggplot(data, aes(x = reorder(as.factor(GT_merge), ELISPOT), y = ELISPOT, color = as.factor(GT_merge))) +
  geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.3), color = "black") +
  scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x, c(2))) +
  annotation_logticks(sides = "l") +
  labs(x="HCV genotype",y=bquote(bold("IFN-"*gamma~"ELISpot (SFU/million PBMC)")), color=NULL) +
  theme(legend.position = "top",
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(size = 12, face = "bold", angle = 90),
        axis.text.y = element_text(size = 12))


save_plot("fig1g.pdf", plot = fig1g, base_aspect_ratio = 2)
save_plot("supp_fig1d.pdf", plot = supp_fig1d,base_aspect_ratio = 1.25)
save_plot("supp_fig1c.pdf", plot = supp_fig1c,base_aspect_ratio = 1.25)
