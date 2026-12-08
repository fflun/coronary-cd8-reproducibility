library(data.table)
library(dplyr)
library(immunarch)
library(ggplot2)
library(xlsx)
library(RColorBrewer)
library(ggsignif)
library(Seurat)

data_path = "~/Documents/Jerome/Kirby/HCV"
cleaned_path = file.path(data_path, "2_cleaned_morecells")
output_path = file.path(data_path, "TCR_plots_and_tables")
dir.create(output_path, showWarnings = F)

# Load metadata file (remove cells which are filtered out or have a negative DPI)
sample_info = read.csv(file.path(data_path, "HCV_metadata_August20_2022.csv"), stringsAsFactors = FALSE)
sample_info2 = read.delim(file.path(cleaned_path, "sample_info.tsv"), quote="")
sample_info2 = sample_info2[sample_info2$DPI >= 0,]
rownames(sample_info) = sample_info$CellID
rownames(sample_info2) = gsub("[.]", "-", sample_info2$CellID)
cells_to_remove = sample_info[! sample_info$CellID %in% sample_info2$CellID, "CellID"]
sample_info = sample_info[rownames(sample_info2),]
remove(sample_info2)

# Load file containing extra TCR from sanger sequencing 
met = read.csv(file.path(data_path, "Extra_metadata_from_sanger_sequenced_cells.csv"), stringsAsFactors = FALSE)
met = met[! met$CellID %in% cells_to_remove,]
met = met[c(2:20, 93:116)]
met[!is.na(met$ELISPOT) & met$ELISPOT >= 211, "ELISPOT_cat"] = "High"
met[!is.na(met$ELISPOT) & met$ELISPOT < 211, "ELISPOT_cat"] = "Low"
met[!is.na(met$DPI) & met$DPI >= 120, "Disease_Stage"] = "Late"
met[!is.na(met$DPI) & met$DPI < 120, "Disease_Stage"] = "Early"

# Split new cells in ones which have multiple tcr (duplicated), and ones which have one tcr (unique_cells)
new = met[! met$CellID %in% sample_info$CellID,]
duplicated = met[met$CellID %in% names(table(met$CellID))[which(table(met$CellID) > 1)],]
unique_cells = met[! met$CellID %in% duplicated$CellID,]

# Keep only one TCR per cell
duplicated = duplicated[is.na(duplicated$TRA_CDR3aa) | duplicated$TRA_CDR3aa %like% "^C.*F$",]
duplicated = duplicated[is.na(duplicated$TRB_CDR3aa) | duplicated$TRB_CDR3aa %like% "^C.*[WF]$",]
cells_without_full_tcr = unique(duplicated$CellID)[which(! unique(duplicated$CellID) %in% unique(duplicated[! is.na(duplicated$clone_aa_sequence),"CellID"]))]
duplicated = duplicated[(! is.na(duplicated$clone_aa_sequence)) | (duplicated$CellID %in% cells_without_full_tcr),]
duplicated = duplicated[!duplicated(duplicated$CellID),]

# recreate met without dupilcated cells now
met = rbind(unique_cells, duplicated)
met = met[met$CellID %in% c(sample_info$CellID, new$CellID),]

# Take only important columns for figures and tables
df = met[c("CellID", "Full_Subject", "Epitope", "DPI", "Disease_Stage", "Disease_Outcome", "viral_load_IU_mL", "raw_library_size",
           "raw_gene_count", "ELISPOT", "ELISPOT_cat", "TRA_CDR3aa", "TRB_CDR3aa", "TRA_CDR3nt", "TRB_CDR3nt", "TRA_expression", "TRA_expression",
           "TRAV", "TRAJ", "TRBV", "TRBD", "TRBJ")]
df$clone_aa_sequence = paste(df$TRA_CDR3aa, df$TRB_CDR3aa, sep = "_")
df$clone_aa_sequence = gsub("(NA_|_NA)", "", df$clone_aa_sequence)
df$clone_aa_sequence = gsub("^NA$", "", df$clone_aa_sequence)
write.csv(df, "~/Downloads/HCV/supplementary_table_s7 (single-cell metadata).csv", row.names = F)
df = df[df$clone_aa_sequence != "" & !is.na(df$ELISPOT),]
df$Sub_epi_dpi = paste(gsub("_", "-", toupper(df$Full_Subject)), df$Epitope, df$DPI, sep="_")


# Figure 3H
entropy_values = unique(df[c("Sub_epi_dpi", "ELISPOT", "ELISPOT_cat", "Disease_Stage")])
for (s in entropy_values$Sub_epi_dpi) {
  entropy_values[entropy_values$Sub_epi_dpi == s, "Shannon_entropy"] = entropy(table(df[df$Sub_epi_dpi == s, "clone_aa_sequence"]))
  entropy_values[entropy_values$Sub_epi_dpi == s, "Shannon_evenness"] = max(entropy(table(df[df$Sub_epi_dpi == s, "clone_aa_sequence"]), .base = exp(1))/log(length(unique(df[df$Sub_epi_dpi == s, "clone_aa_sequence"]))), 0, na.rm = T)
}

pdf(file.path(output_path, "Figure3I_shannon_evenness.pdf"), width = 7, height = 4, onefile = F)
lin_reg = summary(lm(formula = ELISPOT ~ Shannon_evenness, data = entropy_values))
egg::ggarrange(
ggplot(entropy_values, aes(ELISPOT_cat, Shannon_evenness)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point() +
  theme_classic() +
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text.x = element_text(face = "bold", size = 14.5)) +
  scale_color_manual(values = brewer.pal(8, "Set1")) +
  geom_signif(comparisons = list(c("High", "Low")),
              test = "wilcox.test",
              color = "black",
              map_signif_level = F,
              na.rm = T) +
  xlab(bquote(bold("IFN-"*gamma~"ELISPOT"))) +
  ylab("Shannon evenness"),

ggplot(entropy_values, aes(ELISPOT, Shannon_evenness)) +
  geom_point() +
  geom_smooth(method = "lm", se = 0, color = "red") +
  theme_classic() +
  theme(axis.title = element_text(face = "bold", size = 16)) +
  scale_color_manual(values = brewer.pal(8, "Set1")) +
  xlab(bquote(bold("IFN-"*gamma~"ELISPOT (SFU/"*10^6~"cells)"))) +
  ylab("Shannon evenness") +
      labs(title = bquote(~ R^2 ~ "=" ~ .(round(lin_reg$r.squared, 2))*", p ="~.(round(lin_reg$coefficients[2,4], 3)))),
ncol = 2, nrow = 1, widths = c(1,2))
dev.off()

# Table for figure 3H
write.table(entropy_values, file.path(output_path, "entropy_values.csv"), sep = ',', quote = F, row.names = F)

# Save table with all TCR
ft = unique_cells[c("CellID", "Full_Subject", "Epitope", "DPI", "Disease_Stage", "ELISPOT", "ELISPOT_cat",
           "TRA_CDR3aa", "TRB_CDR3aa", "clone_aa_sequence", "TRAV", "TRAJ", "TRBV", "TRBD", "TRBJ")]
ft$Full_Subject = gsub("_", "-", toupper(ft$Full_Subject))
write.table(ft, file.path(output_path, "TCR_table.csv"), sep = ',', quote = F, row.names = F)
ft$sub_epi = paste(ft$Full_Subject, ft$Epitope, sep = "_")

# Supplementary table S6
supp_table_6 = data.frame()
for (s in unique(ft$sub_epi)) {
  tmp = ft[ft$sub_epi == s,]
  supp_table_6 = rbind(supp_table_6, data.frame(
    unique(tmp$Full_Subject),
    unique(tmp$Epitope),
    paste0(nrow(tmp[!is.na(tmp$clone_aa_sequence),]), " (", round(nrow(tmp[!is.na(tmp$clone_aa_sequence),])/nrow(tmp), 2)*100, "%)"),
    length(unique(tmp[!is.na(tmp$clone_aa_sequence), "clone_aa_sequence"])),
    length(which(table(tmp$clone_aa_sequence) > 1)),
    nrow(tmp[!is.na(tmp$TRA_CDR3aa),]),
    length(unique(tmp[!is.na(tmp$TRA_CDR3aa),"TRA_CDR3aa"])),
    length(which(table(tmp$TRA_CDR3aa) > 1)),
    nrow(tmp[!is.na(tmp$TRB_CDR3aa),]),
    length(unique(tmp[!is.na(tmp$TRB_CDR3aa),"TRB_CDR3aa"])),
    length(which(table(tmp$TRB_CDR3aa) > 1))
  ))
}

colnames(supp_table_6) = c(
  "Subject",
  "Epitope",
  "Number of cells with TCRαβ (%)",
  "Unique CDR3αβ",
  "Expanded CDR3αβ clones",
  "Number of cells with CDR3α",
  "Number of unique CDR3α",
  "Number of expanded CDR3α clones",
  "Number of cells with CDR3β",
  "Number of unique CDR3β",
  "Number of expanded CDR3β clones"
)
supp_table_6 = supp_table_6[order(supp_table_6$Subject, decreasing = T),]
write.xlsx(supp_table_6, file.path(output_path, "Supplementary_table_S6.xlsx"), sheetName = "Sheet1", 
           col.names = TRUE, row.names = F, append = FALSE)

