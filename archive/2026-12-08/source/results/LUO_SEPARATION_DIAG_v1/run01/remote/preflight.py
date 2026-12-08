from pathlib import Path
import os,json,sys,subprocess,importlib.metadata as md,hashlib
import numpy as np
import pandas as pd
import numba
from analysis import nearest,sil,execute_jobs
def main(r):
 assert not (r/'preflight.json').exists()
 cfg=json.loads((r/'config.json').read_text())
 assert md.version('umap-learn')=='0.5.12' and numba.get_num_threads()==1
 subprocess.run(['/usr/local/bin/Rscript',str(r/'markers.R'),'preflight',str(r)],check=True,cwd=r)
 rng=np.random.default_rng(cfg['seed']);x=np.concatenate([rng.normal(i*5,1,(80,30)) for i in range(3)]);labels=np.repeat(['a','b','c'],80)
 nn=nearest(x);assert nn.shape==(240,20) and all(i not in a for i,a in enumerate(nn));assert sil(x,labels)>.5
 jobs=[('synthetic_'+v['id'],x,cfg['umap_common'],v['n_neighbors'],v['min_dist'],cfg['seed']) for v in cfg['umap_runs']]
 rec=[]
 for name,z,receipt in execute_jobs(jobs,2):assert z.shape==(240,2);rec.append(dict(name=name,receipt=receipt))
 # Small independent nearest-neighbor distance check, no research input.
 brute=np.argsort(((x[1:]-x[0])**2).sum(axis=1))[:20]+1
 assert set(nn[0])==set(brute)
 receipt=dict(status='PREFLIGHT_PASS',real_research_input_read=False,synthetic_cells=240,synthetic_umaps=len(rec),workers_tested=2,python=sys.version,executable=sys.executable,versions={p:md.version(p) for p in ['umap-learn','numpy','scipy','scikit-learn','numba','pandas','threadpoolctl']},code_hashes={n:hashlib.sha256((r/n).read_bytes()).hexdigest() for n in ['config.json','analysis.py','markers.R','preflight.py']},umap_receipts=rec)
 (r/'preflight.json').write_text(json.dumps(receipt,indent=2));print('PREFLIGHT_PASS',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
