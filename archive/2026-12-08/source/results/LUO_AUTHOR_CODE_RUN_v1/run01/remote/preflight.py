from pathlib import Path
import sys,json,subprocess,hashlib,importlib.metadata as im
import numpy as np,pandas as pd
from common import execute_jobs,nearest

def main(r):
 cfg=json.loads((r/'config.json').read_text());assert not (r/'preflight.json').exists()
 if not (r/'R_preflight.json').exists():subprocess.run(['/usr/local/bin/Rscript','pipeline.R','preflight',str(r)],cwd=r,check=True)
 rp=json.loads((r/'R_preflight.json').read_text());assert rp['status']=='R_PREFLIGHT_PASS'
 assert rp['code_hash']==hashlib.sha256((r/'pipeline.R').read_bytes()).hexdigest()
 assert rp['config_hash']==hashlib.sha256((r/'config.json').read_bytes()).hexdigest()
 x=pd.read_csv(r/'synthetic_harmony25.csv').iloc[:,1:].to_numpy(float)
 jobs=[(s['id'],x,cfg['umap_common'],s['n_neighbors'],s['min_dist'],cfg['seed']) for s in cfg['umap_runs']]
 receipts=[]
 for name,z,rec in execute_jobs(jobs,2):
  assert z.shape==(600,2) and np.isfinite(z).all();receipts.append(dict(id=name,receipt=rec))
 # Analytic smoke check for nearest-neighbor diagnostic without study data.
 arr=np.array([[0.,0.],[1.,0.],[0.,3.],[10.,10.]])
 assert nearest(arr,k=1)[0,0]==1
 files=['config.json','pipeline.R','preflight.py','common.py','analysis.py','driver.py']
 result=dict(status='PREFLIGHT_PASS',real_research_input_read=False,synthetic_cells=600,python=sys.version,versions={p:im.version(p) for p in ['umap-learn','numpy','pandas','scipy','scikit-learn','numba','threadpoolctl']},code_hashes={n:hashlib.sha256((r/n).read_bytes()).hexdigest() for n in files},embedding_receipts=receipts)
 (r/'preflight.json').write_text(json.dumps(result,indent=2));print('PREFLIGHT_PASS',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
