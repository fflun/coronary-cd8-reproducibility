"""MA-L1 M5 output-only checks. Never opens source matrices or membership."""
import csv,gzip,hashlib,json,math,shutil
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
ROOT=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MA_L1_v1')
RUN=ROOT/'run02';CTL=ROOT/'control';P='MA_L1_v1_'
def rows(p):
    with open(p,newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def check(k,ok,detail=''):
    checks.append(dict(check=k,passed=bool(ok),detail=detail))
    if not ok:raise ValueError(k+' '+detail)
def write(name,data):
    with open(RUN/(P+name),'x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
check('new delivery QA only',not (RUN/(P+'delivery_qc.csv')).exists())
for r in rows(RUN/(P+'output_manifest.csv')):
    p=Path(r['path']);check('original output hash '+p.name,sha(p)==r['sha256'] and p.stat().st_size==int(r['bytes']))
scope=rows(RUN/(P+'actual_read_scope.csv'))[0]
check('analysis stages reached',all(scope[x]=='True' for x in ['matrix_structure_complete','signal_extraction_complete','summaries_complete','figures_complete']))
cross=rows(RUN/(P+'barcode_crosswalk.csv'));keys={r['cell_key']:r for r in cross}
check('crosswalk unique 7861',len(cross)==len(keys)==7861)
check('crosswalk namespace unique',len({r['join_key'] for r in cross})==7861)
check('crosswalk T/CD8 totals',(sum(r['T_status']=='KEEP' for r in cross),sum(r['CD8_status']=='KEEP' for r in cross))==(2079,607))
with gzip.open(RUN/(P+'authorized_raw_lineage_counts.csv.gz'),'rt') as f:raw=list(csv.DictReader(f))
check('raw sidecar 62888 rows',len(raw)==62888)
check('raw sidecar unique cell feature',len({(r['cell_key'],r['feature_id']) for r in raw})==62888)
check('exact 7861 cells',set(r['cell_key'] for r in raw)==set(keys))
check('eight slots per cell',set(Counter(r['cell_key'] for r in raw).values())=={8})
values=defaultdict(list);missing=[]
for r in raw:
    check('library key '+r['cell_key']+' '+r['feature_id'],keys[r['cell_key']]['library']==r['library'])
    if r['raw_count']=='NA':
        missing.append(r)
        check('missing semantics '+r['cell_key'],r['library']=='F7' and r['feature_id']=='TCRgd' and r['measurement_status']=='NOT_MEASURED')
    else:
        v=int(r['raw_count']);check('count domain '+r['cell_key']+' '+r['feature_id'],v>=0)
        check('zero semantics '+r['cell_key']+' '+r['feature_id'],r['measurement_status']==('MEASURED_ZERO_TECHNICAL' if v==0 else 'MEASURED_RAW_COUNT'))
        values[(r['library'],r['feature_id'])].append(v)
check('60470 measured /2418 NA',len(raw)-len(missing)==60470 and len(missing)==2418)
white={(r['library'],r['feature_id']) for r in rows(CTL/'MA-L1_authorized_lineage_features_v1.csv')}
check('exact 23 measured pairs',set(values)==white and len(values)==23)
signals=rows(RUN/(P+'signal_summary.csv'))
for s in signals:
    a=np.array(values[(s['library'],s['feature'])]);pos=a[a>0]
    ok=int(s['n_measured'])==len(a) and int(s['zero_n'])==int((a==0).sum()) and math.isclose(float(s['zero_fraction']),float((a==0).mean()))
    for label,v in [('all',a),('positive',pos)]:
        for q in [0,.25,.5,.75,.9,.95,.99,1]:
            got=s[label+'_q'+str(q)]
            ok=ok and (got=='NA' if len(v)==0 else math.isclose(float(got),float(np.quantile(v,q))))
    check('recomputed summary '+s['library']+' '+s['feature'],ok)
post=rows(RUN/(P+'input_pre_post.csv'));check('23 inputs unchanged',len(post)==23 and all(r['unchanged']=='True' for r in post))
contexts=rows(RUN/(P+'lineage_context_summary.csv'))
for r in contexts:
    if int(r['n_measured'])<20 or (r['context_field']=='working_lineage' and r['context'] in ['Other_T','unresolved_or_nonT']):
        check('sparse/unresolved label '+r['library']+' '+r['context'],r['interpretation']=='SPARSE/NOT_EVALUABLE')
write('delivery_qc.csv',checks)
for name in ['MA_L1_v1_run02_prelaunch_fixture.json','MA_L1_v1_run02_code_diff.patch','MA_L1_v1_run02_fixture.py']:
    check('supplement not existing '+name,not (RUN/name).exists());shutil.copy2(CTL/name,RUN/name)
shutil.copy2(__file__,RUN/(P+'run02_delivery_qc.py'))
summary={'delivery_checks_passed':len(checks),'measured_slots':60470,'not_measured_slots':2418,'input_hashes_unchanged':len(post),'matrix_read_by_delivery_qc':False}
print(json.dumps(summary,indent=2))
