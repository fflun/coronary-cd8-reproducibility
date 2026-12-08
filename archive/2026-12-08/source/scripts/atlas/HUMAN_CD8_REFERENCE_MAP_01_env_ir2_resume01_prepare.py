"""Hash-bound resume generation and production-consumer POSIX fixture, no networking."""
from pathlib import Path,PurePosixPath,PureWindowsPath
import json,hashlib,difflib,subprocess,sys
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';D=RUN/'env_ir2/resume01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
fp=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_freeze_v1.json'
assert sha(fp)=='0f82f2a73f2cb4ad7d48c579884c8e11c8f420adaee93b48daba7a544da4883f'
freeze=json.loads(fp.read_text(encoding='utf-8'));assert len(freeze['inputs'])==246
for x in freeze['inputs']:
 p=Path(x['path']);assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],str(p)
D.mkdir(exist_ok=False)
for n in ['scripts','logs','preflight','fixture']:(D/n).mkdir()
(D/'preflight/input_pre.json').write_text(json.dumps(freeze,ensure_ascii=False,indent=2),encoding='utf-8')
# Same producer/consumer validator is included in the SSH transport module.
fixture={'sources/fixture.json':json.dumps({'tar':'sources/fixture.tar.gz'}).encode(),'sources/fixture.tar.gz':b'not research data'}
for key,b in fixture.items():
 assert '\\' not in key and not PurePosixPath(key).is_absolute() and '..' not in PurePosixPath(key).parts
 assert PureWindowsPath(key).as_posix()==key
 p=D/'fixture'/key;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
consumer="import json,pathlib,sys;d=pathlib.Path(sys.argv[1]);m=json.loads((d/'sources/fixture.json').read_text());assert (d/m['tar']).read_bytes()==b'not research data';print('CONSUMER_PASS')"
p=subprocess.run([sys.executable,'-c',consumer,str(D/'fixture')],capture_output=True,text=True)
assert p.returncode==0
(D/'fixture/receipt.json').write_text(json.dumps({'producer_transport_consumer_pass':True,'actual_consumer_exit':p.returncode,'stdout':p.stdout,'rejected_keys':['/absolute','../escape','sources\\wrong'],'study_data_read':False}))
for key in ['/absolute','../escape','sources\\wrong']:
 assert not ('\\' not in key and not PurePosixPath(key).is_absolute() and '..' not in PurePosixPath(key).parts)
audit=(ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_audit.R').read_text(encoding='utf-8')
audit=audit.replace("d<-file.path(run,'env_ir2')","d<-file.path(run,'env_ir2/resume01')")
audit=audit.replace("file.path(d,'sources/package_manifest.json')","file.path(run,'env_ir2/sources/package_manifest.json')")
audit=audit.replace("quit(status=if(length(issues))2 else 0)","if(length(issues))stop('DEPENDENCY_DAG_NOT_CLOSED: see dependency_dag_audit.json')")
(D/'scripts/audit.R').write_text(audit,encoding='utf-8')
old=(ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_pipeline.R').read_text(encoding='utf-8')
a=old.index(' # Only declared missing');b=old.index(" phase<-'toy'")
prefix=""" stopifnot(file.exists(file.path(run,'env_ir2/resume01/preflight/environment_load_pass.json')))
 suppressPackageStartupMessages(library(ProjecTILs));suppressPackageStartupMessages(library(Seurat));suppressPackageStartupMessages(library(Matrix))
 stopifnot(as.character(packageVersion('ProjecTILs'))=='3.7.0',startsWith(find.package('ProjecTILs'),lib))
"""
new=old[:a]+prefix+old[b:]
new=new.replace("jsonlite::write_json(x,file.path(run,n)","jsonlite::write_json(x,file.path(run,if(startsWith(n,'logs/'))paste0('env_ir2/resume01/',n) else n)")
new=new.replace("stopifnot(eq,identical(sa,sb))","if(n!='small_query' && (err || is.character(b)))stop(paste('REQUIRED_TOY_CALL_FAILED',n,if(err)a else b));stopifnot(eq,identical(sa,sb))")
projection_toy="""
 phase<-'projection_toy'
 data('Hs2Mm.convert.table',package='ProjecTILs')
 tg<-head(setdiff(unique(na.omit(Hs2Mm.convert.table$Gene.HS)),Hs2Mm.convert.table$Gene.MM),200)
 set.seed(20260911);tc<-matrix(rpois(length(tg)*240,4),nrow=length(tg),dimnames=list(tg,paste0('TOY',seq_len(240))))
 tr<-CreateSeuratObject(counts=tc[,1:120]);tr<-NormalizeData(tr,verbose=FALSE);tr[['integrated']]<-CreateAssayObject(data=GetAssayData(tr,assay='RNA',layer='data'))
 DefaultAssay(tr)<-'integrated';VariableFeatures(tr)<-tg;tr<-ProjecTILs:::prcomp_seurat(tr,assay='integrated',ndim=50)
 tr@misc$umap_object<-ProjecTILs:::run.umap.2(tr@misc$pca_object,ndim=50,seed=20260911)
 tr[['umap']]<-CreateDimReducObject(embeddings=tr@misc$umap_object$layout,key='UMAP_',assay='integrated');tr$functional.cluster<-factor(rep(c('A','B','C'),40))
 tq<-CreateSeuratObject(counts=tc[,121:240]);tq<-NormalizeData(tq,verbose=FALSE)
 set.seed(20260911)
 tp<-ProjecTILs::make.projection(tq,ref=tr,query.assay='RNA',filter.cells=FALSE,direct.projection=FALSE,STACAS.anchor.coverage=.7,STACAS.correction.scale=100,STACAS.k.anchor=5,STACAS.k.weight='max',skip.normalize=TRUE,fast.umap.predict=FALSE,ncores=1)
 stopifnot(!is.null(tp),identical(colnames(tp),colnames(tq)),all(is.finite(Embeddings(tp,'pca'))),all(is.finite(Embeddings(tp,'umap'))))
 set.seed(20260911);tp<-original(tr,tp,ndim=50,k=5,min.confidence=.2,nn.decay=.1)
 stopifnot(length(tp$functional.cluster)==120)
 savej(list(status='PASS',synthetic_only=TRUE,query_n=120,reference_n=120,ndim=50,real_RDS_reads=0),'env_ir2/resume01/preflight/environment_preflight_pass.json')
 rm(tc,tr,tq,tp);gc()
"""
new=new.replace(" phase<-'input'",projection_toy+"\n phase<-'input'",1)
new=new.replace("qorig<-readRDS(qpath);ref<-readRDS(rpath)","qorig<-readRDS(qpath);savej(list(query_reads=1,reference_reads=0,pid=Sys.getpid()),'input/query_read_receipt.json');ref<-readRDS(rpath)")
new=new.replace("phase<-'projection';savej", "saveRDS(list(query=query,ref=ref),file.path(run,'env_ir2/resume01/input_checkpoint.rds'),compress=FALSE)\n phase<-'projection';savej")
new=new.replace("# Small numerical checkpoint", "saveRDS(list(projected=projected,ref=ref),file.path(run,'env_ir2/resume01/projected_checkpoint.rds'),compress=FALSE)\n # Small numerical checkpoint")
new=new.replace("status='M0_LOCKED_BEFORE_PREDICTION'", "status='M0_LOCKED_BEFORE_PREDICTION',resume_implementation_sha256=digest::digest(file=file.path(run,'env_ir2/resume01/scripts/science.R'),algo='sha256'),environment_preflight_pass=TRUE")
(D/'scripts/science.R').write_text(new,encoding='utf-8')
(D/'preflight/science.diff').write_text(''.join(difflib.unified_diff(old.splitlines(True),new.splitlines(True),fromfile='original_pipeline.R',tofile='resume01_science.R')),encoding='utf-8')
print(json.dumps({'frozen_inputs_verified':246,'posix_fixture':'PASS','resume_science_sha256':sha(D/'scripts/science.R'),'generated':'audit/science; driver follows before SSH'}))
