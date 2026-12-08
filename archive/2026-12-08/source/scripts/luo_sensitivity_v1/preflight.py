from pathlib import Path
import sys,json,subprocess,hashlib,importlib.metadata as md
import numpy as np
from common import execute_jobs,nearest,sil

def main(r):
    cfg=json.loads((r/'config.json').read_text());assert not (r/'preflight.json').exists()
    if not (r/'R_preflight.json').exists():
        subprocess.run(['/usr/local/bin/Rscript','pipeline.R','preflight',str(r)],cwd=r,check=True)
    rp=json.loads((r/'R_preflight.json').read_text());assert rp['status']=='R_PREFLIGHT_PASS'
    assert rp['code_hash']==hashlib.sha256((r/'pipeline.R').read_bytes()).hexdigest()
    assert rp['config_hash']==hashlib.sha256((r/'config.json').read_bytes()).hexdigest()
    x=np.random.default_rng(cfg['seed']).normal(size=(240,50));x[:80,:10]+=5
    jobs=[('synthetic30',x[:,:30],cfg['umap_common'],30,.3,cfg['seed']),('synthetic50',x,cfg['umap_common'],30,.3,cfg['seed'])]
    for name,z,receipt in execute_jobs(jobs,2):assert z.shape==(240,2) and np.isfinite(z).all()
    nn=nearest(x);brute=np.argsort(np.sum((x[1:]-x[0])**2,axis=1))[:20]+1;assert set(nn[0])==set(brute)
    import pandas as pd
    from analysis import score
    labels=np.repeat(['A','B','C'],80);context=pd.DataFrame(dict(new_cluster=labels,dataset=labels,sample_batch=labels))
    values=score(x,context,labels,nn);assert values['ARI_to_original']==1
    assert abs(values['same_original_cluster']-float((labels[nn]==labels[:,None]).mean()))<1e-12
    assert np.isnan(score(x[:1],context.iloc[:1],labels[:1])['same_dataset'])
    res=dict(status='PREFLIGHT_PASS',real_research_input_read=False,R_synthetic_cells=708,minimum_RPCA_batch_tested=48,umap_workers=2,python=sys.version,versions={p:md.version(p) for p in ['umap-learn','numpy','scipy','scikit-learn','numba','pandas','threadpoolctl']},code_hashes={n:hashlib.sha256((r/n).read_bytes()).hexdigest() for n in ['config.json','pipeline.R','preflight.py','common.py','analysis.py']})
    (r/'preflight.json').write_text(json.dumps(res,indent=2));print('PREFLIGHT_PASS',flush=True)

if __name__=='__main__':main(Path(sys.argv[1]))
