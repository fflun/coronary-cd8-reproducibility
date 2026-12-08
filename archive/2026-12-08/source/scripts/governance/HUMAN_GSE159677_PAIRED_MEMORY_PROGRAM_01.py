"""Single authorized descriptive paired program; no tests, clustering or RDS reads."""
import os,sys,json,hashlib,shutil,csv,math,statistics
from pathlib import Path
from datetime import datetime,timezone
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import numpy as np
import pandas as pd
TASK='HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01'
RUN=ROOT/'results/HUMAN_GSE159677_PAIRED_MEMORY_PROGRAM_01_v1/run01'
TAB=ROOT/'results/tables'; P=TASK+'_v1_'
OLD='HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_v1_'
GENES=['TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2']
PAT=['Patient_1','Patient_2','Patient_3']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def log(action,**kw):
    with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=datetime.now(timezone.utc).isoformat(),action=action,**kw))+'\n')
def js(x,p):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def table(name,x):
    df=x if isinstance(x,pd.DataFrame) else pd.DataFrame(x)
    df.to_csv(TAB/(P+name+'.csv'),index=False,na_rep='NA',encoding='utf-8-sig')
def score(x,total):return np.log1p(x/total[:,None]*10000).mean(axis=1)
RESUME='--resume-depth' in sys.argv
if RUN.exists() and not RESUME:raise RuntimeError('Existing run: inspect receipts, do not repeat scoring')
if RESUME:
    assert (RUN/'design_freeze.json').exists() and (TAB/(P+'cell_memory_scores.csv')).exists() and not (RUN/'result_receipt.json').exists()
    log('technical_resume',failure='Pandas 3 read-only to_numpy mask',fix='copy=True for writable Boolean mask',reuse_saved_scores=True,scientific_rules_changed=False)
else:RUN.mkdir(parents=True)
log('preflight_start',scientific_input_read=False)
# Only synthetic values before environment receipt.
x=np.array([[0.,0.],[1.,0.],[1.,1.]])
assert np.allclose(score(x,np.array([10.,10.,10.])),[0,np.log(1001)/2,np.log(1001)])
assert np.median([0,1,2,3])==1.5 and np.mean([1.,2.,3.])==2
assert np.quantile([0.,10.],.1,method='linear')==1
assert (20>=20) and not (19>=20) and math.isnan(float('nan'))
if not RESUME:js(dict(status='PASS',python=sys.version,numpy=np.__version__,pandas=pd.__version__,synthetic_checks=7,scientific_input_read=False,workers=1,internal_threads=1),(RUN/'environment_preflight.json'))
else:assert json.loads((RUN/'environment_preflight.json').read_text())['pandas']==pd.__version__
task=ROOT/'reports/tasks'/f'{TASK}_executor_task_v1.md'
manifest=pd.read_csv(TAB/(OLD+'output_manifest.csv'))
inp=[TAB/(OLD+n+'.csv') for n in ['author_CD8_fixed8_detection_ledger','tissue_coverage','gene_mapping','sample_pairing_source_map']]
inp += [ROOT/'reports/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_completion_v1.md',TAB/(OLD+'output_manifest.csv')]
for p in inp[:-1]:
    row=manifest[manifest.path==p.relative_to(ROOT).as_posix()];assert len(row)==1
    assert sha(p)==row.iloc[0].sha256 and p.stat().st_size==int(row.iloc[0]['bytes'])
protected=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in inp]
if not RESUME:
    js(dict(status='DESIGN_FROZEN_BEFORE_SCORE',inputs=protected,task_sha256=sha(task),script_sha256=sha(Path(__file__)),genes=GENES,score='mean(log1p(10000*gene/all_retained_gene_total))',patients=PAT,endpoint='equal_patient_mean_of_AC_minus_PA_tissue_medians'),RUN/'design_freeze.json')
    for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,RUN/(n+'.before'))
else:
    frozen=json.loads((RUN/'design_freeze.json').read_text());assert frozen['inputs']==protected and frozen['task_sha256']==sha(task)
    js(dict(original_script_sha256=frozen['script_sha256'],corrected_script_sha256=sha(Path(__file__)),repair='Writable mask copy; resumes from saved cell scores',scientific_change=False),RUN/'technical_fix_receipt.json')
log('design_frozen',task_sha256=sha(task))
d=pd.read_csv(inp[0]);assert len(d)==6450 and d.barcode.is_unique
assert set(d.patient)==set(PAT) and set(d.tissue)=={'PA','AC'}
assert set(d.final_low_level_celltypes)=={'CD8_TEM','CD8_TEFF'}
expected={(PAT[0],'PA'):122,(PAT[0],'AC'):1312,(PAT[1],'PA'):882,(PAT[1],'AC'):2904,(PAT[2],'PA'):188,(PAT[2],'AC'):1042}
assert d.groupby(['patient','tissue']).size().to_dict()==expected
x=d[GENES].to_numpy(float);tot=d.counts_total.to_numpy(float)
assert np.isfinite(x).all() and (x>=0).all() and np.equal(x,np.round(x)).all()
assert np.isfinite(tot).all() and (tot>0).all() and (x.sum(axis=1)<=tot).all()
assert np.array_equal((x>0).sum(axis=1),d.n_memory_genes_detected)
if RESUME:
    saved=pd.read_csv(TAB/(P+'cell_memory_scores.csv'))
    assert saved.barcode.tolist()==d.barcode.tolist() and np.array_equal(saved[GENES].to_numpy(),x) and np.array_equal(saved.counts_total.to_numpy(),tot)
    d=saved;L=d[['log_'+g for g in GENES]].to_numpy()
else:
    L=np.log1p(x/tot[:,None]*10000);d['memory_score']=L.mean(axis=1)
    for i,g in enumerate(GENES):d['log_'+g]=L[:,i]
    table('cell_memory_scores',d)
tissues=[];genes=[]
for (p,t),a in d.groupby(['patient','tissue'],sort=True):
    v=a.memory_score
    tissues.append(dict(patient=p,tissue=t,n=len(a),median=v.median(),q25=v.quantile(.25),q75=v.quantile(.75),mean=v.mean(),zero_fraction=(v==0).mean(),TEM_n=(a.final_low_level_celltypes=='CD8_TEM').sum(),TEFF_n=(a.final_low_level_celltypes=='CD8_TEFF').sum(),median_counts=a.counts_total.median(),median_nFeature=a.nFeature.median()))
    for g in GENES:genes.append(dict(patient=p,tissue=t,gene=g,n=len(a),detected_n=(a[g]>0).sum(),detection_fraction=(a[g]>0).mean(),mean_log=a['log_'+g].mean()))
if not RESUME:table('tissue_summary',tissues);table('gene_context',genes)
def paired(df,method,minimum=20,col='memory_score'):
    out=[]
    for p in PAT:
        a=df[(df.patient==p)&(df.tissue=='PA')];b=df[(df.patient==p)&(df.tissue=='AC')]
        eligible=len(a)>=minimum and len(b)>=minimum
        out.append(dict(method=method,patient=p,PA_n=len(a),AC_n=len(b),eligible=eligible,PA_median=a[col].median() if len(a) else np.nan,AC_median=b[col].median() if len(b) else np.nan,D=b[col].median()-a[col].median() if eligible else np.nan,reason='evaluable' if eligible else 'at_least_one_tissue_below_fixed_minimum'))
    return out
primary=paired(d,'primary')
if not RESUME:table('paired_primary',primary)
base={r['patient']:r['D'] for r in primary}
mask=np.zeros(len(d),bool);ranges=[]
for p in PAT:
    m=(d.patient==p).to_numpy(copy=True)
    for field in ['counts_total','nFeature']:
        a=d.loc[(d.patient==p)&(d.tissue=='PA'),field].to_numpy();b=d.loc[(d.patient==p)&(d.tissue=='AC'),field].to_numpy()
        qa=np.quantile(a,[.1,.9],method='linear');qb=np.quantile(b,[.1,.9],method='linear')
        lo=max(qa[0],qb[0]);hi=min(qa[1],qb[1])
        m &= (d[field].to_numpy()>=lo)&(d[field].to_numpy()<=hi)
        ranges.append(dict(patient=p,field=field,PA_p10=qa[0],PA_p90=qa[1],AC_p10=qb[0],AC_p90=qb[1],common_lower=lo,common_upper=hi))
    mask|=m
table('depth_ranges',ranges)
sens=paired(d,'minimum_50',50)+paired(d[mask],'common_depth')
for state in ['CD8_TEM','CD8_TEFF']:sens+=paired(d[d.final_low_level_celltypes==state],state)
for r in sens:r['same_patient_unrestricted_D']=base[r['patient']]
table('sensitivity_patient',sens)
summaries=[]
for name,rows in [('primary',primary)]+[(name,[r for r in sens if r['method']==name]) for name in ['minimum_50','common_depth','CD8_TEM','CD8_TEFF']]:
    good=[r for r in rows if r['eligible']];vals=[r['D'] for r in good]
    summaries.append(dict(method=name,eligible_patients=len(good),equal_patient_mean_D=np.mean(vals) if len(vals)>=3 else np.nan,same_patients_unrestricted_mean_D=np.mean([base[r['patient']] for r in good]) if len(vals)>=3 else np.nan,n_positive=sum(v>0 for v in vals),n_negative=sum(v<0 for v in vals),n_zero=sum(v==0 for v in vals),scope='patient-level descriptive summary' if len(vals)>=3 else 'individual values only; group summary NA'))
table('sensitivity_summary',summaries)
loo=[dict(omitted_patient=p,remaining_patients=2,mean_D=np.mean([base[q] for q in PAT if q!=p]),scope='influence diagnostic; not independent confirmation') for p in PAT];table('leave_one_patient_out',loo)
logo=[]
for i,g in enumerate(GENES):
    temp=d[['patient','tissue']].copy();temp['score7']=np.delete(L,i,axis=1).mean(axis=1)
    rows=paired(temp,'omit_'+g,col='score7')
    for r in rows:logo.append(dict(omitted_gene=g,patient=r['patient'],D=r['D']))
table('leave_one_gene_out_patient',logo)
logos=[dict(omitted_gene=g,mean_D=np.mean([r['D'] for r in logo if r['omitted_gene']==g]),positive_patients=sum(r['D']>0 for r in logo if r['omitted_gene']==g)) for g in GENES];table('leave_one_gene_out_summary',logos)
# Second arithmetic implementation using Python math/statistics, without another expression read.
checks=0
for row in d.itertuples(index=False):
    v=statistics.fmean(math.log1p(10000*getattr(row,g)/row.counts_total) for g in GENES)
    assert math.isclose(v,row.memory_score,rel_tol=1e-12,abs_tol=1e-12);checks+=1
for r in primary:
    pa=d[(d.patient==r['patient'])&(d.tissue=='PA')].memory_score.tolist();ac=d[(d.patient==r['patient'])&(d.tissue=='AC')].memory_score.tolist()
    assert math.isclose(statistics.median(ac)-statistics.median(pa),r['D'],abs_tol=1e-12);checks+=1
assert np.isclose(summaries[0]['equal_patient_mean_D'],statistics.fmean(base.values()));checks+=1
assert np.isclose(summaries[0]['equal_patient_mean_D'],summaries[1]['equal_patient_mean_D']);checks+=1
for r in protected:
    r['post_sha256']=sha(ROOT/r['path']);r['unchanged']=r['post_sha256']==r['sha256'];assert r['unchanged']
table('input_integrity',protected)
js(dict(status='PASS',checks=checks,failures=0,method='second math/statistics implementation in same execution; not separate external review'),RUN/'numeric_QA.json')
result=dict(status='COMPLETE / EXPLORATORY PAIRED DESCRIPTION / AWAITING REVIEW / STOPPED',patients=3,cells=6450,main_mean_D=float(summaries[0]['equal_patient_mean_D']),D=base,LOO_min=float(min(r['mean_D'] for r in loo)),LOO_max=float(max(r['mean_D'] for r in loo)),RDS_read=False,new_candidates=False,DE=False,P_values=False)
js(result,RUN/'result_receipt.json');log('execution_complete',**result)
print(json.dumps(result));print(pd.DataFrame(summaries).to_string(index=False))
