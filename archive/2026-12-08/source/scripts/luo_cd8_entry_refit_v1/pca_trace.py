from control import call,RUN
import json
r=call('reuse_B_PCA_readonly',r'''
assert (d/'review_done.json').exists()
code=""".libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library','/home/data/t130627/R_libs',.libPaths()));suppressPackageStartupMessages(library(Seurat));args<-commandArgs(TRUE);z<-readRDS(args[1]);data.table::fwrite(data.frame(barcode=colnames(z),Embeddings(z,'luo_pca')),args[2])"""
(d/'reuse_B_PCA.R').write_text(code)
src=q/'after_graph.rds';before=hashlib.sha256(src.read_bytes()).hexdigest()
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4')
with open(d/'reuse_B_PCA.log','x') as log:
 rc=subprocess.call(['/usr/local/bin/Rscript',str(d/'reuse_B_PCA.R'),str(src),str(d/'B_pca.csv')],env=env,stdout=log,stderr=subprocess.STDOUT)
assert rc==0
after=hashlib.sha256(src.read_bytes()).hexdigest();assert before==after
py=json.loads((b/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
script="""
from pathlib import Path
import os,json,numpy as np,pandas as pd
from scipy.spatial import cKDTree
os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4]);d=Path.cwd()
b=pd.read_csv('B_pca.csv').set_index('barcode');c=pd.read_csv('pca.csv').set_index('barcode').loc[b.index]
def knn(x):
 ii=cKDTree(x).query(x,k=21,workers=4)[1]
 return np.stack([a[a!=i][:20] for i,a in enumerate(ii)])
bb=knn(b.values);cc=knn(c.values);overlap=np.mean([len(set(a)&set(v))/20 for a,v in zip(bb,cc)])
(d/'review_tables/B_C_PCA_trace.json').write_text(json.dumps(dict(common_cells=len(b),B_C_PCA_k20_overlap=float(overlap),recomputed_B=False)))
"""
(d/'pca_trace.py').write_text(script)
with open(d/'pca_trace.log','x') as log:rc2=subprocess.call([py,'pca_trace.py'],cwd=d,env=env,stdout=log,stderr=subprocess.STDOUT)
assert rc2==0
receipt=dict(B_checkpoint_before=before,B_checkpoint_after=after,R_exit=rc,diagnostic_exit=rc2,result=json.loads((d/'review_tables/B_C_PCA_trace.json').read_text()))
(d/'B_PCA_reuse_receipt.json').write_text(json.dumps(receipt));print(json.dumps(receipt))
''',120)
(RUN/'B_PCA_reuse_receipt.json').write_text(json.dumps(r,indent=2));print(r)
