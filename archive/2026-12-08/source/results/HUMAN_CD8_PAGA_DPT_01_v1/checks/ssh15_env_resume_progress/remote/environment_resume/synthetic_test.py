
import json,inspect,importlib.metadata as im
import numpy as np,pandas as pd,scanpy as sc,anndata as ad,matplotlib
matplotlib.use('Agg')
from skmisc.loess import loess
from scipy.sparse.csgraph import connected_components
from scipy.stats import gaussian_kde
rng=np.random.default_rng(253903)
a=ad.AnnData(rng.normal(size=(120,30)));a.obsm['X_pca']=a.X.copy();a.obs['cluster']=pd.Categorical(np.repeat(['0','1','2'],40));a.var_names=[f'g{i}' for i in range(30)]
sc.settings.n_jobs=1
sc.pp.neighbors(a,n_neighbors=15,n_pcs=30,use_rep='X_pca',metric='euclidean',method='umap',random_state=253903)
sc.tl.paga(a,groups='cluster',model='v1.2',use_rna_velocity=False)
sc.tl.diffmap(a,n_comps=15,random_state=253903);a.uns['iroot']=0
sc.tl.dpt(a,n_dcs=10,n_branchings=0)
assert np.isfinite(a.obs.dpt_pseudotime).all() and a.obs.dpt_pseudotime.iloc[0]==0
x=np.linspace(0,1,120);y=x*x;fit=loess(x,y,span=.5,degree=2);fit.fit();p=fit.predict(np.linspace(.01,.99,30),stderror=False);assert np.isfinite(p.values).all()
assert np.isfinite(gaussian_kde(x,bw_method='scott')(x)).all()
import matplotlib.pyplot as plt
fig,ax=plt.subplots();sc.pl.paga_path(a,nodes=['0','1','2'],keys=['g0','g1'],n_avg=10,normalize_to_zero_one=False,use_raw=False,show=False,ax=ax);fig.savefig('synthetic_paga_path.png');plt.close(fig)
versions={n:im.version(n) for n in ['scanpy','anndata','numpy','scipy','pandas','igraph','matplotlib','scikit-misc','statsmodels','numba','umap-learn']}
open('receipt.json','w').write(json.dumps(dict(status='ENVIRONMENT_SYNTHETIC_PASS',real_expression_read=False,versions=versions,paga_signature=str(inspect.signature(sc.tl.paga)),dpt_signature=str(inspect.signature(sc.tl.dpt)),paga_path_signature=str(inspect.signature(sc.pl.paga_path)),workers=2,inner_threads=1,memory_budget_gib=12),indent=2))
