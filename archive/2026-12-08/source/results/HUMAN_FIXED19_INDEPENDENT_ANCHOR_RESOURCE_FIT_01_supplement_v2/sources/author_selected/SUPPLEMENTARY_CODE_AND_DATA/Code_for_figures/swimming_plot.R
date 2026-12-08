# Load packages
library(ggplot2)
library(ggpubr)
library(data.table)
library(RColorBrewer)

# Paths
data_path = "~/Downloads/HCV/swimming_plot_fig1"

# SWIMMING PLOT:
swim1 = read.csv(file.path(data_path, "swimming_plot_values.csv"), stringsAsFactors = FALSE)
swim1 = swim1[swim1$DPI >= 0,]
swim1 = swim1[swim1$DPI <= max(swim1[swim1$Subject == "CH-221",]$DPI, na.rm = T),]
swim1$Viraemia = "Viraemic    " # Add spaces as a hack to increase space between legend items
swim1[swim1$Viral_load == "0",]$Viraemia = "Non-viraemic    "
swim1$Viral_load = NULL
swim2 = read.csv(file.path(data_path, "escape_table2.csv"), stringsAsFactors = FALSE)
swim1$num_epitopes = 1
swim1$num_escapes = 0
for (s in unique(swim1$Subject)) {
  swim1[swim1$Subject == s, "num_epitopes"] = nrow(swim2[swim2$Subject == s,])
  swim1[swim1$Subject == s, "num_escapes"] = nrow(swim2[swim2$Subject == s & swim2$Escapes == "Yes",])
}
swim1[swim1$Subject %in% c("CH-221", "CH-132", "CH-059"), "num_escapes"] = "unknown"
remove(swim2)
# CHANGE SUBJECT NAMES
swim1[swim1$Subject == "CL-786FX", "Subject"] = "CL-MCRL"
swim1[swim1$Subject == "CL-089", "Subject"] = "CL-3089"
swim1[swim1$Subject == "CH-132", "Subject"] = "CH-3132 *"
swim1[swim1$Subject == "CH-059", "Subject"] = "CH-4059 *"
swim1[swim1$Subject == "CH-023", "Subject"] = "CH-3023"
swim1[swim1$Subject == "CH-240", "Subject"] = "CH-3240"
swim1[swim1$Subject == "CH-256", "Subject"] = "CH-3256"
swim1[swim1$Subject == "CH-0485FX", "Subject"] = "CH-HOKD"
swim1[swim1$Subject == "CH-086MX", "Subject"] = "CH-THDS"
swim1[swim1$Subject == "CH-221", "Subject"] = "CH-3221 *"

subject_order = c('CH-4059 *',
                  'CH-3132 *',
                  'CH-3221 *',
                  'CH-THDS',
                  'CH-3240',
                  'CH-3023',
                  'CH-3256',
                  'CH-684MX',
                  'CH-HOKD',
                  'CL-101',
                  'CL-087',
                  'CL-231',
                  'CL-277',
                  'CL-3089',
                  'CL-360',
                  'CL-364',
                  'CL-MCRL')

swim1 = merge(swim1, data.frame("Subject" = subject_order, "order" = seq(1,length(subject_order))), by = "Subject", all.x = T)
swim1$label <- paste0(swim1$Subject, " (", swim1$num_epitopes, ", ", swim1$num_escapes)

pdf(file.path(data_path, "swimming_plot.pdf"), height = 4, width = 7)
ggplot(swim1, aes(DPI, order, color=Viraemia)) +
  geom_point(size=1) +
  theme_bw() +
  ylab(NULL) +
  scale_y_continuous(breaks = 1:length(unique(swim1$Subject)),
                     labels = subject_order,
                     sec.axis = sec_axis(~.,
                                         breaks = 1:length(unique(swim1$Subject)),
                                         labels = gsub('\\)$', "", gsub('^.*?\\(', "", unique(swim1[order(swim1$order),]$label))))) +
  theme(legend.title = element_blank(),
        legend.position = "top",
        legend.text = element_text(size = 12),
        legend.key.size = unit(0.3, "cm"),
        panel.grid.minor.y = element_blank(),
        plot.caption = element_text(hjust = 0)) +
  xlab(expression(bold("Days post-infection"))) + labs(caption = "* No ELISpot data available") + 
  guides(color = guide_legend(override.aes = list(size = 2))) +
  scale_colour_manual(values=brewer.pal(8, "Set1")[c(7,8)])
dev.off()
