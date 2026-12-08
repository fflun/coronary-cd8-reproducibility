from pathlib import Path
import json, shutil, pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_GSE155512_TNK_v1/run01'
RUN.mkdir(parents=True,exist_ok=False)
parent=ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01/exports'
cfg=json.loads((parent/'config.json').read_text())
audit=json.loads((ROOT/'results/LUO_GSE155512_ENTRY_AUDIT_v1/run01/config.json').read_text())
cfg.update(task='LUO_GSE155512_TNK_v1',authorization_date='2026-11-14',cells=audit['cells'],scope='Authorized 727-cell T/NK method transfer; no final CD8 gate applied',resources={'compute_CPU':4,'compute_GiB':24,'UMAP_threads':1,'UMAP_execution':'sequential: 727 cells; avoid duplicate R object loading and Python startup'})
cfg['panel']=list(dict.fromkeys(cfg['panel']+audit['genes']))
(RUN/'config.json').write_text(json.dumps(cfg,indent=2))
for name in ['author_GSE155512.R','evidence_methods.R']:shutil.copy2(parent/name,RUN/name)
source=(ROOT/'scripts/luo_gse155512_author_v1/pipeline.R').read_text()
source=source.split("if (phase=='preflight') {")[0]
source+=r'''
extra_umap <- function(o) {
 labs <- as.character(Idents(o))
 o <- RunUMAP(o,reduction='harmony',dims=1:10,umap.method='umap-learn',n.epochs=200,n.neighbors=50,min.dist=.5,seed.use=seed,reduction.name='umap_harmony',verbose=FALSE)
 check(identical(labs,as.character(Idents(o))),'same_clusters_two_UMAPs')
 fwrite(data.frame(barcode=colnames(o),cluster=labs,Embeddings(o,'umap_harmony')),'embedding_harmony.csv')
 write_json(o@commands[[tail(grep('RunUMAP',names(o@commands),value=TRUE),1)]]@params,'harmony_UMAP_params.json',auto_unbox=TRUE,pretty=TRUE)
 o
}
fresh <- function(parent,cells) {
 c <- GetAssayData(parent,layer='counts')[,cells,drop=FALSE]
 md <- parent[[]][cells,,drop=FALSE]
 o <- CreateSeuratObject(c,meta.data=md,min.cells=0,min.features=0)
 check(identical(colnames(o),cells),'subset_cell_order')
 check(Matrix::nnzero(GetAssayData(o,layer='counts')-c)==0,'subset_counts_exact')
 o
}
if(phase=='preflight') {
 genes <- unique(c(panel,paste0('SYN',1:2100)))
 mat <- matrix(rpois(length(genes)*300,1.2),nrow=length(genes),dimnames=list(genes,paste0('CELL',1:300)))
 for(j in 1:3)mat[(j*40):(j*40+39),((j-1)*100+1):(j*100)]<-mat[(j*40):(j*40+39),((j-1)*100+1):(j*100)]+6
 o<-CreateSeuratObject(as(mat,'dgCMatrix'));o$orig.ident<-rep(c('004','005','006'),100)
 o<-fresh(o,colnames(o)[1:240]);o<-fit_author(o);o<-extra_umap(o);export_evidence(o,TRUE);record_environment('preflight')
 write_json(list(status='PREFLIGHT_PASS',real_input_read=FALSE,hashes=hashes()),'preflight.json',auto_unbox=TRUE,pretty=TRUE)
 quit(status=0)
}
pre<-fromJSON('preflight.json');check(pre$status=='PREFLIGHT_PASS'&&identical(pre$hashes,hashes()),'preflight_valid')
check(!file.exists('science_started.json'),'no_duplicate_fit')
path<-file.path(cfg$base,'results/LUO_GSE155512_AUTHOR_v1/run01/author_alldata.rds')
before<-digest(file=path,algo='sha256')
write_json(list(parent_sha=before,started=as.character(Sys.time())),'science_started.json',auto_unbox=TRUE)
parent<-readRDS(path);check(ncol(parent)==8867&&nrow(parent)==17157,'verified_parent_dimensions')
o<-fresh(parent,cfg$cells);rm(parent);gc();check(ncol(o)==727,'727_fixed_cells')
original_counts<-digest(GetAssayData(o,layer='counts'),algo='sha256')
o<-fit_author(o);o<-extra_umap(o);export_evidence(o);record_environment('scientific')
check(digest(GetAssayData(o,layer='counts'),algo='sha256')==original_counts,'counts_unchanged')
check(digest(file=path,algo='sha256')==before,'parent_unchanged')
saveRDS(o,'TNK727.rds')
write_json(list(status='COMPLETE',cells=ncol(o),clusters=length(unique(Idents(o))),parent_sha=before,counts_hash=original_counts,scope=cfg$scope,hashes=hashes()),'done.json',auto_unbox=TRUE,pretty=TRUE)
'''
(RUN/'pipeline.R').write_text(source,encoding='utf-8')
worker=(ROOT/'scripts/luo_gse155512_author_v1/worker.py').read_text().split('def download(sample):')[0].replace('64*1024**3','24*1024**3').replace('GiB=64','GiB=24')
worker+='''
if run_r('preflight'): raise SystemExit('Preflight failed; no real object read')
archive=RUN/'preflight_evidence';archive.mkdir()
for file in list(RUN.iterdir()):
    if file.is_file() and (file.name.endswith(('.csv','.csv.gz','.rds')) or file.name in ('actual_UMAP_params.json','harmony_UMAP_params.json','missing_markers.json')):
        shutil.move(str(file),str(archive/file.name))
if run_r('compute'): raise SystemExit('Compute failed; no automatic retry')
(RUN/'worker_finished.json').write_text(json.dumps(dict(complete=True,time=now())))
'''
(RUN/'worker.py').write_text(worker)
control=(ROOT/'scripts/luo_gse155512_author_v1/control.py').read_text().replace('LUO_GSE155512_AUTHOR_v1','LUO_GSE155512_TNK_v1').replace('(Path(__file__).parent/name).read_bytes()','(RUN/name).read_bytes()').replace('available>70*1024**3','available>30*1024**3').replace('synthetic preflight then two-worker downloads then compute','synthetic subset and paired UMAP preflight then 727-cell fit')
Path(__file__).with_name('control.py').write_text(control)
shutil.copy2(ROOT/'AGENTS.md',RUN/'AGENTS_authorization_snapshot.md')
print(RUN)
