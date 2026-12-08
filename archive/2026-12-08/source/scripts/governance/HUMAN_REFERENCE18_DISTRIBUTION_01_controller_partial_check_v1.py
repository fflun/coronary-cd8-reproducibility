"""Verify only v3 artifacts already written before the historical-grain error."""
import csv,json,hashlib,math
from pathlib import Path
from collections import Counter,defaultdict
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]; B=R/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/resume02';T=B/'tables'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def idx(rows,fields):
    d={tuple(r[k] for k in fields):r for r in rows}; assert len(d)==len(rows); return d
def check(r,cs):
    n=len(cs);a=sum(c['author_label']=='CD8.TPEX' for c in cs)
    assert int(r['n_CD8'])==n and int(r['n_reference_label18'])==a
    assert int(r['n_frozen_candidate127'])==sum(c['legacy_membership']=='candidate127' for c in cs)
    assert int(r['n_frozen_supporting473'])==sum(c['legacy_membership']=='supporting473' for c in cs)
    assert r['label_CD8_proportion'] in ('','NA') if n==0 else math.isclose(float(r['label_CD8_proportion']),a/n,abs_tol=1e-14)
prefix='atlas_CD8_metadata_gate01_reviewed_v1_';P=R/'results/tables'
pred=read(R/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv');meta=read(P/(prefix+'cell_metadata.csv'))
samples=read(P/(prefix+'sample_manifest.csv'));donors=read(P/(prefix+'donor_manifest.csv'))
pi=idx(pred,['barcode']);mi=idx(meta,['barcode']);si=idx(samples,['dataset','sample_id']);di=idx(donors,['dataset','manifest_key'])
assert len(pi)==len(mi)==16323 and pi.keys()==mi.keys()
assert Counter(c['legacy_membership'] for c in pred)==Counter(neither=15723,candidate127=127,supporting473=473)
group=defaultdict(list)
for p in pred:
    m=mi[(p['barcode'],)];group[(m['dataset'],m['sample_id'])].append(p)
ov=read(T/'cell_source_overlay.csv');oi=idx(ov,['barcode']);assert oi.keys()==pi.keys()
for k,p in pi.items():
    m=mi[k];o=oi[k]
    assert all(o['prediction_'+f]==v for f,v in p.items())
    assert all(o['reviewed_'+f]==v for f,v in m.items())
    assert o['source_unit_key']=='::'.join((m['dataset'],m['sample_id']))
    assert o['technical_scrublet_fields_usage']=='NOT_USED_IN_DISTRIBUTION'
so=read(T/'sample_distribution.csv');sidx=idx(so,['dataset','sample_id']);assert sidx.keys()==si.keys() and len(so)==54
for k,r in sidx.items():
    check(r,group[k]);assert all(r[f]==v for f,v in si[k].items())
dout=read(T/'donor_pool_distribution.csv');didx=idx(dout,['dataset','manifest_key']);assert didx.keys()==di.keys() and len(dout)==44
for k,r in didx.items():
    d=di[k];cs=[p for s in d['sample_ids'].split(';') for p in group[(d['dataset'],s)]];check(r,cs)
    assert all(r[f]==v for f,v in d.items())
dc=read(T/'donor_condition_distribution.csv')
for r in dc:check(r,[p for s in r['sample_ids'].split(';') for p in group[(r['dataset'],s)]])
old=read(P/'atlas_CD8_B0_distribution01_donor_pool_coverage.csv');oldidx=idx(old,['dataset','record_key'])
for r in old:
    if r['dataset']=='GSE314596':
        assert r['record_key']=='GSE314596_ALL_WORKING_UNITS'
        now=[d for d in dout if d['dataset']=='GSE314596'];assert len(now)==26
        assert int(r['n_CD8'])==sum(int(d['n_CD8']) for d in now)==13330
    else:
        assert int(r['n_CD8'])==int(didx[(r['dataset'],r['record_key'])]['n_CD8'])
missing=[d for k,d in didx.items() if k not in oldidx]
assert len(missing)==29
assert all(d['dataset']=='GSE314596' or int(d['n_CD8'])==0 for d in missing)
auth=json.loads((P/'HUMAN-REFERENCE18-DISTRIBUTION-01_authorization_freeze_v1.json').read_text(encoding='utf-8-sig'))
for r in auth['inputs']:
    p=R/r['relative_path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
positives=[r for r in so if int(r['n_reference_label18'])>0]
result=dict(time=datetime.now(timezone.utc).isoformat(),status='PARTIAL_TABLES_VERIFIED_NOT_TASK_COMPLETE',
    cells=16323,candidate127=127,supporting473=473,reference_labels=18,samples=len(so),positive_CD8_samples=sum(int(r['n_CD8'])>0 for r in so),
    positive_label_samples=len(positives),donor_pool_working_records=len(dout),donor_condition_rows=len(dc),
    historical_B0_rows=len(old),historical_compatible_direct_rows=15,historical_compatible_aggregate_rows=1,
    historical_missing_current_keys=29,missing_zero_donors=[{'dataset':d['dataset'],'key':d['manifest_key']} for d in missing if int(d['n_CD8'])==0],
    positive_samples=[{k:r[k] for k in ('dataset','sample_id','donor_id','condition_analysis','n_CD8','n_reference_label18','label_CD8_proportion')} for r in positives],
    accepted_files=[{'relative_path':p.relative_to(R).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in T.glob('*.csv')],
    original_field_roundtrip=True,RDS_reads=0,SSH=0,new_expression_analysis=0)
out=R/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/controller_review_v1/controller_partial_check_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='accepted_files'},ensure_ascii=False))
