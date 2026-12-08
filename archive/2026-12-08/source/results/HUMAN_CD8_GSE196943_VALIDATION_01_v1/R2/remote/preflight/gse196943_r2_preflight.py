from pathlib import Path
import sys,json,subprocess,io,resource
import numpy as np,scipy
from scipy import sparse
from scipy.io import mmwrite,mmread
root=Path(sys.argv[1]);out=root/'preflight';out.mkdir(exist_ok=True)
a=np.fromstring('0 2 3 0',sep=' ',dtype=np.int32);assert a.tolist()==[0,2,3,0]
b=io.BytesIO();mmwrite(b,sparse.csr_matrix(a.reshape(1,-1)));b.seek(0);assert np.array_equal(mmread(b).toarray(),a.reshape(1,-1))
rcode=r'''suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest);library(ggplot2)})
future::plan('sequential');set.seed(20261019)
stopifnot(as.character(packageVersion('Seurat'))=='5.5.1',as.character(packageVersion('Matrix'))=='1.7.4')
m<-matrix(rpois(500*120,1),500,120,dimnames=list(paste0('g',1:500),paste0('c',1:120)))
x<-CreateSeuratObject(as(m,'dgCMatrix'),min.cells=0,min.features=0);x<-NormalizeData(x,scale.factor=10000,verbose=FALSE)
x<-FindVariableFeatures(x,nfeatures=100,verbose=FALSE);x<-ScaleData(x,features=VariableFeatures(x),verbose=FALSE);x<-RunPCA(x,npcs=10,seed.use=20261019,verbose=FALSE)
x<-FindNeighbors(x,dims=1:10,k.param=20,graph.name=c('toy_nn','toy_snn'),verbose=FALSE)
x<-FindClusters(x,graph.name='toy_snn',resolution=.4,algorithm=1,random.seed=20261019,verbose=FALSE)
x<-RunUMAP(x,dims=1:10,n.neighbors=30,seed.use=20261019,verbose=FALSE)
stopifnot(all(is.finite(Embeddings(x,'umap'))),all(Matrix::rowSums(x[['toy_nn']])==20))
stopifnot(identical(unlist(parallel::mclapply(1:2,function(i)i*i,mc.cores=2)),c(1L,4L)))
write_json(list(status='PASS',packages=setNames(lapply(c('Seurat','SeuratObject','Matrix','jsonlite','digest','ggplot2','uwot','future'),function(p)as.character(packageVersion(p))),c('Seurat','SeuratObject','Matrix','jsonlite','digest','ggplot2','uwot','future')),R=R.version.string,real_object_read=FALSE),commandArgs(TRUE)[1],auto_unbox=TRUE,pretty=TRUE)
'''
(out/'synthetic.R').write_text(rcode)
p=subprocess.run(['/usr/local/bin/Rscript',str(out/'synthetic.R'),str(out/'R_ENVIRONMENT.json')],capture_output=True,text=True)
(out/'R.stdout').write_text(p.stdout);(out/'R.stderr').write_text(p.stderr);assert p.returncode==0,p.stderr
(out/'COMPLETE.json').write_text(json.dumps(dict(status='ENVIRONMENT_SYNTHETIC_PASS',Python=sys.version,numpy=np.__version__,scipy=scipy.__version__,R_receipt=json.loads((out/'R_ENVIRONMENT.json').read_text()),no_real_inputs_read=True),indent=2));print('ENVIRONMENT_SYNTHETIC_PASS')
