Sys.setlocale('LC_CTYPE','English_United States.utf8')
.libPaths(c('C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
library(Matrix);library(jsonlite)
base<-'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients'
out<-lapply(list.dirs(base,recursive=FALSE),function(p){x<-readRDS(file.path(p,'bounded_extraction.rds'));list(patient=basename(p),fields=names(x),elements=lapply(x,function(a)list(class=class(a),dim=dim(a),columns=if(is.data.frame(a))names(a)else NULL,features=if(is.matrix(a)||inherits(a,'Matrix'))head(rownames(a),20)else NULL)))})
write_json(out,'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/receipts/GSE253902_cached_inventory.json',pretty=TRUE,auto_unbox=TRUE)
