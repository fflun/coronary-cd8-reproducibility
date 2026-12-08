"""Second implementation from small exported count ledger, no models or new endpoints."""
import csv,math,statistics,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];T=ROOT/'results/tables';P='HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_v1_'
R=ROOT/'results/HUMAN_GSE159677_PAIRED_MEMORY_PROGRAM_01_v1/run01'
def read(n):
    with (T/(P+n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
G=['TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2'];d=read('cell_memory_scores');checks=0
def ck(a,b):
    global checks
    assert math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-12),(a,b)
    checks+=1
for a in d:
    a['_v']=[math.log1p(10000*float(a[g])/float(a['counts_total'])) for g in G]
    a['_s']=statistics.fmean(a['_v']);ck(a['_s'],a['memory_score'])
def q(values,p):
    x=sorted(values);i=(len(x)-1)*p;lo=math.floor(i);hi=math.ceil(i)
    return x[lo]+(i-lo)*(x[hi]-x[lo])
ranges={}
for r in read('depth_ranges'):
    a=[float(x[r['field']]) for x in d if x['patient']==r['patient'] and x['tissue']=='PA'];b=[float(x[r['field']]) for x in d if x['patient']==r['patient'] and x['tissue']=='AC']
    lo=max(q(a,.1),q(b,.1));hi=min(q(a,.9),q(b,.9));ck(lo,r['common_lower']);ck(hi,r['common_upper']);ranges[(r['patient'],r['field'])]=(lo,hi)
base={}
for r in read('paired_primary')+read('sensitivity_patient'):
    cells=[x for x in d if x['patient']==r['patient']]
    if r['method']=='common_depth':cells=[x for x in cells if all(ranges[(x['patient'],f)][0]<=float(x[f])<=ranges[(x['patient'],f)][1] for f in ['counts_total','nFeature'])]
    elif r['method'] in ['CD8_TEM','CD8_TEFF']:cells=[x for x in cells if x['final_low_level_celltypes']==r['method']]
    pa=[x['_s'] for x in cells if x['tissue']=='PA'];ac=[x['_s'] for x in cells if x['tissue']=='AC']
    ck(len(pa),r['PA_n']);ck(len(ac),r['AC_n']);ck(statistics.median(pa),r['PA_median']);ck(statistics.median(ac),r['AC_median'])
    cutoff=50 if r['method']=='minimum_50' else 20
    assert (len(pa)>=cutoff and len(ac)>=cutoff)==(r['eligible']=='True');checks+=1
    ck(statistics.median(ac)-statistics.median(pa),r['D'])
    if r['method']=='primary':base[r['patient']]=float(r['D'])
for r in read('leave_one_patient_out'):ck(statistics.fmean(v for k,v in base.items() if k!=r['omitted_patient']),r['mean_D'])
for r in read('leave_one_gene_out_patient'):
    i=G.index(r['omitted_gene']);a={t:[statistics.fmean(v for j,v in enumerate(x['_v']) if j!=i) for x in d if x['patient']==r['patient'] and x['tissue']==t] for t in ['PA','AC']}
    ck(statistics.median(a['AC'])-statistics.median(a['PA']),r['D'])
out=dict(status='PASS',checks=checks,failures=0,implementation='stdlib math/statistics/explicit linear quantile; same controller, not external review',RDS_read=False,new_endpoints=False)
(R/'second_implementation_QA.json').write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out))
