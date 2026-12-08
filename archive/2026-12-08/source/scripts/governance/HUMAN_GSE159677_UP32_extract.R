# Extract published gene-set membership without running enrichment or WGCNA.
Sys.setlocale("LC_CTYPE","English_United States.utf8")
library(jsonlite)
run <- "results/HUMAN_GSE159677_UP32_READINESS_01_v1"
x <- readRDS(file.path(run,"sources/gsea_wgcna.rds"))
sets <- attr(x,"geneSets",exact=TRUE)
g <- sets[["UP-32"]]
stopifnot(length(g)==250,!anyDuplicated(g),all(nzchar(g)))
genes <- readRDS(file.path(run,"sources/genes.rds"))
print(head(g));print(sum(g %in% genes$gene_symbol));print(sum(g %in% as.character(genes$gene_entrez)))
write.csv(data.frame(source_order=seq_along(g),source_id=g),file.path(run,"UP32_source_members.csv"),row.names=FALSE)
write.csv(genes[,c("gene_symbol","gene_entrez")],file.path(run,"source_symbol_entrez_map.csv"),row.names=FALSE)
write_json(list(source_slot="geneSets[['UP-32']]",n=length(g),unique_n=length(unique(g)),source_setSize=attr(x,"result",exact=TRUE)$setSize[attr(x,"result",exact=TRUE)$ID=="UP-32"],scientific_models_executed=FALSE),file.path(run,"membership_extraction.json"),pretty=TRUE,auto_unbox=TRUE)
