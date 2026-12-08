library(dplyr)
library(ggplot2)
library(data.table)
library(ggsignif)
library(ggpubr)
library(openxlsx)
library(RColorBrewer)
library(scales)

data_path = "~/Documents/Jerome/Kirby/HCV"
colours_list = c(brewer.pal(9, "Set1"),
                 brewer.pal(12, "Set3"))
setwd(data_path)

VV = read.xlsx("ViralLoad_SE.xlsx",sheet=1,startRow = 1, skipEmptyRows = FALSE, cols=c(1:11))
VV$DPI = as.numeric(VV$DPI)
VV = VV[! is.na(VV$DPI) & VV$DPI > 0 & VV$DPI < 800,] # Take only positive DPI
VV$Viral.load = as.numeric(VV$Viral.load)
VV$Shannon.entropy<-as.numeric(VV$Shannon.entropy)
VV$Shannon.entropy.Non.Syn<-as.numeric(VV$Shannon.entropy.Non.Syn)
VV$Disease_Stage = ifelse(VV$DPI < 120, "Early", "Late")
VV$log_vl = log10(VV$Viral.load + 1)
VV$Disease = paste0(VV$Disease, "s")


pdf("Supp_figure_1a.pdf", height = 4, width = 5)
ggplot(VV, aes(y=(Viral.load+1), x=DPI))  + 
  geom_point(aes(color=Disease), size = 2, alpha = 0.7) +
  geom_smooth(aes(color=Disease),method=loess, se=TRUE, fullrange=TRUE) +
  theme_bw() + 
  scale_color_manual(labels = c("Ch", "Cl"), 
                     values = c("#3ac948", "#5d0095")) +
  scale_x_continuous(name = "Days post-infection",
                     breaks = seq(0, 810, 120)) + 
  scale_y_log10(name = "Viral load (IU/ml)",
                breaks = trans_breaks("log10", function(x) 10^x)) + 
  scale_fill_manual(values = c("#3ac948", "#5d0095")) +
  theme(legend.position = "top",
        legend.title=element_blank(),
        legend.text = element_text(size = 12, face = "bold"),
        legend.key.size = unit(2, "line"),
        legend.background=element_blank(),
        axis.title = element_text(size = 18, face = "bold"),
        axis.text.x = element_text(size = 18, face = "bold"),
        axis.text.y = element_text(size = 18)) +
  coord_cartesian(ylim = c(0.7, 10^8.5), xlim = c(30, 770))
dev.off()


#function to plot  the box plots
plot_box <- function(input, marker, pop, group){
  ggplot(input,  aes_string(y=marker, x=pop, color = group)) +
    geom_boxplot(outlier.shape = NA, size = 1) + theme_bw() +
    geom_jitter(shape=16, position=position_jitter(0.2), color = "black") +
    scale_color_manual(values=c("#3ac948", "#5d0095")) +
    xlab("") +
    theme(axis.title.y = element_text(size = 16, face = "bold"),
          axis.text.x = element_text(size = 10, face = "bold"),
          axis.text.y = element_text(size = 10),
          legend.position = "none")
}

# Analysis of SHANNON ENTROPY 
# USED THIS IN FIG 1d
pdf("Fig1d.pdf")
plot_box(subset(VV, DPI<=120), "Shannon.entropy", "Disease", "Disease") + ylab("Viral genome shannon entropy") + ggtitle("DPI ≤ 120")
dev.off()

# SUPP FIG 1b
pdf("Supp_fig_1b.pdf", onefile = F)
ggarrange(
  plot_box(subset(VV, DPI<=90), "Shannon.entropy", "Disease", "Disease") + ylab("Shannon entropy") + ggtitle("All mutations (<90 DPI)"),
  plot_box(subset(VV, DPI<=90), "Shannon.entropy.Non.Syn", "Disease", "Disease") + ylab("Shannon entropy") + ggtitle("Non-synonymous mutations (<90 DPI)")
)
dev.off()


plot_big_boxplot <- function(input, marker, xaxis, group, ylb=NULL, xlb=NULL, rotate_x_axis=T, sigs = T, remove_ns = T, distance_to_add = .4, show_points = T, distance_above = 0.5) {
  tmp = input[c(marker, xaxis, group)]
  tmp = tmp[! is.na(tmp[[marker]]),]
  tmp[[xaxis]] = gsub(" ", "\n", tmp[[xaxis]])
  tmp[[xaxis]] = as.factor(tmp[[xaxis]])
  tmp[[group]] = as.factor(tmp[[group]])
  tmp = tmp[!is.na(tmp[[xaxis]]) & !is.na(tmp[[group]]),]
  
  p = ggplot(tmp,  aes_string(y=marker, x=xaxis, color=group)) +
    geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
    scale_color_manual(values=brewer.pal(8, "Set1")) +
    xlab(xlb) + ylab(ifelse(is.null(ylb), marker, ylb))+
    theme(axis.title.y = element_text(size = 14, face = "bold"),
          axis.text.x = element_text(size = 12, face = "bold"),
          axis.text.y = element_text(size = 12),
          legend.title = element_blank(),
          legend.position = "top",
          legend.text = element_text(size=14))
  if (show_points) p = p + geom_point(position=position_jitterdodge(seed = 1234),
                                      show.legend = F)
  if (rotate_x_axis) p = p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
  if (sigs) {
    p.values <- sapply(split(tmp, tmp[[xaxis]]), function(x){wilcox.test(get(marker)~get(group), x)$p.value})
    if (length(unique(tmp[[xaxis]])) == 2) {
      p.values = c(p.values,
                   sapply(split(tmp, tmp[[group]]), function(x){wilcox.test(get(marker)~get(xaxis), x)$p.value}))
    }
    labels <- symnum(p.values, corr = FALSE, cutpoints = c(0,  .001,.01,.05, 1), symbols = c("***","**","*","n.s."))
    if (show_points) {
      y.values <- sapply(split(tmp, tmp[xaxis]), function(x){max(sapply(split(x, x[group]), function(xx){max(x[marker])}))})+distance_to_add
    } else {
      y.values <- sapply(split(tmp, tmp[xaxis]), function(x){max(sapply(split(x, x[group]), function(xx){boxplot(x[marker], plot=F)$stats[5, ]}))})+distance_to_add
    }
    max_y_val = max(y.values, na.rm = T)
    y.values = c(y.values, max_y_val + distance_above, max_y_val + distance_above*2)[1:length(p.values)]
    xmin.values = c(sort(unique(as.numeric(tmp[[xaxis]])))-.19, rep(sort(unique(as.numeric(tmp[[group]])))[1], length(unique(as.numeric(tmp[[group]])))) + c(-.19, .19))[1:length(p.values)]
    xmax.values = c(sort(unique(as.numeric(tmp[[xaxis]])))+.19, rep(sort(unique(as.numeric(tmp[[group]])))[2], length(unique(as.numeric(tmp[[group]])))) + c(-.19, .19))[1:length(p.values)]
    
    if (remove_ns) {
      n.s <- which(p.values>=.05)
      if (length(n.s)<length(p.values) && length(n.s) > 0) {
        p.values <- round(p.values[-n.s],7)
        labels <- labels[-n.s]
        y.values <- y.values[-n.s]
        xmin.values <- xmin.values[-n.s]
        xmax.values <- xmax.values[-n.s]
      }
    }
    p = p + geom_signif(y_position = y.values, xmin =xmin.values, xmax = xmax.values, annotations = p.values, color = 'black') + ylim(NA, max(max(y.values + 0.2), max_y_val))
  }
  return(p)
}

pdf(file.path(data_path, "Fig1c_Viral_load_boxplot.pdf"), height = 4, width = 5)
plot_big_boxplot(VV, "log_vl", "Disease_Stage", "Disease", rotate_x_axis = F) +
  scale_color_manual(values=c("#3ac948", "#5d0095")) +
  ylab(bquote(bold("Viral Load (log"[10]*"(IU/mL))"))) + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(size = 16))
dev.off()
