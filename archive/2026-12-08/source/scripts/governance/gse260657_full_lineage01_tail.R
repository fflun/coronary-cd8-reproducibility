args<-commandArgs(trailingOnly=TRUE);out<-args[1]
suppressPackageStartupMessages(library(jsonlite))
# Complete only the metadata summary after an UTF-8 BOM header mismatch.
# Existing PCA, HVG and neighbors are consumed, never recomputed here.
meta<-read.csv(file.path(out,"blind_cells.csv"),fileEncoding="UTF-8-BOM",check.names=FALSE)
stopifnot(all(c("blind_id","plate","endogenous_reads","detected_endogenous_features")%in%names(meta)))
nn<-read.csv(file.path(out,"neighbors_index.csv"),check.names=FALSE)
pc<-read.csv(file.path(out,"pca_coordinates.csv"),check.names=FALSE)
stopifnot(nrow(meta)==7690,identical(meta$blind_id,nn$blind_id),identical(meta$blind_id,pc$blind_id),ncol(pc)==31,ncol(nn)==21)
idx<-as.matrix(nn[,-1]);stopifnot(all(idx>=1&idx<=7690),all(idx!=row(idx)))
same<-vapply(seq_len(nrow(meta)),function(i) mean(meta$plate[idx[i,]]==meta$plate[i]),numeric(1))
stopifnot(all(is.finite(same)),all(same>=0&same<=1))
write.csv(data.frame(blind_id=meta$blind_id,plate=meta$plate,same_plate_neighbor_fraction=same),file.path(out,"neighborhood_plate_context.csv"),row.names=FALSE)
hvg<-read.csv(file.path(out,"hvg2000.csv"))
write_json(list(status="PASS",cells=nrow(meta),hvg=nrow(hvg),pcs=30,k=20,median_same_plate_neighbor_fraction=median(same),seed=260657,no_clustering=TRUE,no_HLA=TRUE,technical_tail="UTF-8-BOM header read only; reused completed PCA and neighbors"),file.path(out,"space_complete.json"),auto_unbox=TRUE,pretty=TRUE)
