"""Independent acceptance checks of delivered CSVs; no expression reads."""
import csv,hashlib,json,math
from pathlib import Path
from collections import Counter,defaultdict
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/resume02'
OUT=ROOT/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/controller_review_v1'
PFX='results/tables/atlas_CD8_metadata_gate01_reviewed_v1_'
checks=[]
def check(name,ok):
    checks.append({'check':name,'pass':bool(ok)})
    assert ok,name
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def h(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def artifact(base,r):
    p=(base/r['relative_path']).resolve()
    check('artifact:'+str(p.relative_to(ROOT)),p.is_file() and p.stat().st_size==int(r['bytes']) and h(p)==r['sha256'])
def js(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def idx(rs,fs):
    d={tuple(r[f] for f in fs):r for r in rs};check('unique:'+','.join(fs)+':'+str(len(rs)),len(d)==len(rs));return d
def truth(x):return str(x).lower()=='true'
def compare_counts(row,cs):
    n=len(cs);t=sum(p['author_label']=='CD8.TPEX' for p in cs)
    check('counts:'+str(row.get('source_unit_key',row.get('unit_key',row.get('dataset'))))+':'+str(row.get('condition_analysis','')),
        int(row['n_CD8'])==n and int(row['n_reference_label18'])==t and
        int(row['n_frozen_candidate127'])==sum(p['legacy_membership']=='candidate127' for p in cs) and
        int(row['n_frozen_supporting473'])==sum(p['legacy_membership']=='supporting473' for p in cs))
    check('ratio:'+str(n)+':'+str(t),(row['label_CD8_proportion'] in ('','NA') if n==0 else math.isclose(float(row['label_CD8_proportion']),t/n,abs_tol=1e-14)))
pred=read(ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv')
meta=read(ROOT/(PFX+'cell_metadata.csv'));samples=read(ROOT/(PFX+'sample_manifest.csv'));donors=read(ROOT/(PFX+'donor_manifest.csv'))
pi=idx(pred,['barcode']);mi=idx(meta,['barcode']);si=idx(samples,['dataset','sample_id'])
check('16323_exact_barcode',len(pi)==16323 and pi.keys()==mi.keys())
check('frozen_roles',Counter(r['legacy_membership'] for r in pred)==Counter(candidate127=127,supporting473=473,neither=15723))
ts={p['barcode'] for p in pred if p['author_label']=='CD8.TPEX'}
check('18_neither',len(ts)==18 and all(pi[(b,)]['legacy_membership']=='neither' for b in ts))
group=defaultdict(list)
for p in pred:
    m=mi[(p['barcode'],)];group[(m['dataset'],m['sample_id'])].append(p)
prov=read(RUN/'tables/reference18_provenance.csv')
ids=read(ROOT/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/cell_coverage_trace.csv')
check('18_provenance_exact',len(prov)==18 and {r['barcode'] for r in prov}==ts and {(r['cell_label'],r['barcode']) for r in prov}=={(r['cell_label'],r['barcode']) for r in ids})
for r in prov:
    m=mi[(r['barcode'],)];s=si[(m['dataset'],m['sample_id'])]
    check('provenance:'+r['cell_label'],all(r[f]==s[f] for f in ('dataset','sample_id','sample_batch','condition_analysis','donor_id','donor_status','tissue_site')) and r['treatment_value']=='UNKNOWN')
overlay=read(RUN/'tables/cell_source_overlay.csv');oi=idx(overlay,['barcode'])
check('overlay_exact',oi.keys()==pi.keys())
for b,p in pi.items():
    o=oi[b];m=mi[b]
    assert all(o['prediction_'+f]==v for f,v in p.items()),('prediction_changed',b)
    assert all(o['reviewed_'+f]==v for f,v in m.items()),('reviewed_changed',b)
    assert o['source_unit_key']=='::'.join((m['dataset'],m['sample_id']))
check('every_original_field_preserved',True)
sampleout=read(RUN/'tables/sample_distribution.csv');soi=idx(sampleout,['dataset','sample_id'])
check('54_skeleton',len(sampleout)==54 and soi.keys()==si.keys())
for k,r in soi.items():compare_counts(r,group[k])
check('zero_denominators',sum(int(r['n_CD8'])==0 for r in sampleout)==5)
dout=read(RUN/'tables/donor_pool_distribution.csv');doi=idx(dout,['dataset','manifest_key'])
check('44_disjoint',len(dout)==44 and sum(int(r['n_CD8']) for r in dout)==16323 and sum(int(r['n_reference_label18']) for r in dout)==18)
for d in donors:
    cells=[p for s in d['sample_ids'].split(';') for p in group[(d['dataset'],s)]]
    r=doi[(d['dataset'],d['manifest_key'])];compare_counts(r,cells)
    check('donor_semantics:'+r['unit_key'],all(r[f]==d[f] for f in ('row_type','donor_id','donor_evidence','sample_ids','n_known_individual_donors_in_pool')))
dsout=read(RUN/'tables/dataset_distribution.csv')
for r in dsout:compare_counts(r,[p for p in pred if p['dataset']==r['dataset']])
condout=read(RUN/'tables/condition_and_independent_unit_coverage.csv')
for r in condout:
    ss=[s for s in samples if s['dataset']==r['dataset'] and s['condition_analysis']==r['condition_analysis']]
    cs=[p for s in ss for p in group[(s['dataset'],s['sample_id'])]];compare_counts(r,cs)
    check('condition_donors:'+r['dataset']+r['condition_analysis'],int(r['n_CD8_positive_donor_groups'])==len({s['donor_id'] for s in ss if s['donor_id'] and group[(s['dataset'],s['sample_id'])]}))
    check('no_inference',not truth(r['disease_inference_authorized']) and not truth(r['pseudobulk_authorized']))
dc=read(RUN/'tables/donor_condition_distribution.csv')
for r in dc:compare_counts(r,[p for s in r['sample_ids'].split(';') for p in group[(r['dataset'],s)]])
p4=[r for r in dc if r['dataset']=='GSE317680' and r['donor_id']=='P4']
check('P4_not_two_donors',len(p4)==2 and len([r for r in dout if r['dataset']=='GSE317680' and r['donor_id']=='P4'])==1)
conc=read(RUN/'tables/concentration_and_coverage.csv')
for r in conc:
    rows={'sample':sampleout,'donor_pool_working':dout,'dataset':dsout}[r['level']]
    rows=[v for v in rows if r['scope']=='ALL' or v['dataset']==r['scope']]
    ns=sorted([int(v['n_reference_label18']) for v in rows],reverse=True)
    check('concentration:'+r['level']+r['scope'],int(r['n_skeleton_units'])==len(rows) and int(r['n_label_positive_units'])==sum(n>0 for n in ns) and int(r['max_unit_n'])==max(ns) and int(r['top3_n'])==sum(ns[:3]))
qc=read(RUN/'tables/qc_checks.csv');check('executor_QC_no_fail',not any(r['status']=='FAIL' for r in qc))
man=js(RUN/'output_manifest.json');files=man['files'];check('manifest_unique',len(files)==len({r['relative_path'] for r in files}))
for r in files:artifact(RUN,r)
actual={p.relative_to(RUN).as_posix() for p in RUN.rglob('*') if p.is_file() and p.name!='output_manifest.json'}
check('manifest_covers_every_run_file',actual=={r['relative_path'] for r in files})
for r in man.get('scripts',[]):artifact(ROOT,r)
req=js(RUN/'required_artifact_manifest.json')
for r in req:artifact(RUN,r)
for p in sorted((RUN/'logs').rglob('*input*post*.json')):
    values=js(p)
    if isinstance(values,list):
        for r in values:
            if 'relative_path' in r and 'bytes' in r and 'sha256' in r:artifact(ROOT,r)
auth=js(ROOT/'results/tables/HUMAN-REFERENCE18-DISTRIBUTION-01_authorization_freeze_v1.json')
for r in auth['inputs']:artifact(ROOT,r)
exitrec=js(RUN/'logs/actual_exit.json');check('actual_exit_zero',exitrec['exit_code']==0 and bool(exitrec['tool_chunk_id']))
state=js(RUN/'delivery_status.json');check('actual_delivery',state['status']=='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW' and not state['downstream_started'])
summary=dict(captured_utc=datetime.now(timezone.utc).isoformat(),status='NUMERIC_AND_DELIVERY_CHECKS_PASS_PENDING_CONTROLLER_INTERPRETATION',checks=checks,
    n_checks=len(checks),output_artifacts=len(files),required_artifacts=len(req),executor_qc=dict(Counter(r['status'] for r in qc)),
    datasets=dsout,positive_samples=[r for r in sampleout if int(r['n_reference_label18'])>0],
    positive_donors=[r for r in dout if r['row_type']=='verified_donor' and int(r['n_reference_label18'])>0],
    concentration=next(r for r in conc if r['level']=='sample' and r['scope']=='ALL'),
    actual_exit=exitrec,manifest_sha256=h(RUN/'output_manifest.json'),pre_acceptance_status_sha256=h(ROOT/'STATUS.md'),RDS_reads=0,SSH=0)
OUT.mkdir(parents=True,exist_ok=True)
with (OUT/'controller_delivery_check_v1.json').open('x',encoding='utf-8') as f:json.dump(summary,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in summary.items() if k not in ('checks','positive_samples','positive_donors','datasets')},ensure_ascii=False))
