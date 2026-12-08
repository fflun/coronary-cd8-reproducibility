"""Independent small-table reconciliation; no protein values or upstream rerun."""
import csv, json, hashlib
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[2]
O=ROOT/'results/MA_ID_ADT_01_v1/run01'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def ck(name,ok,detail):
    checks.append(dict(check=name,pass_check=bool(ok),detail=detail));assert ok,name
manifest=json.loads((O/'output_manifest.json').read_text())
ck('all formal gate artifacts',all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in manifest['artifacts']),len(manifest['artifacts']))
fr=json.loads((ROOT/'results/tables/MA-ID-ADT-01_task_freeze_v1.json').read_text())
ck('all frozen input pre-post before Controller STATUS update',all(sha(ROOT/r['path'])==r['sha256'] for r in fr['inputs']),len(fr['inputs']))
f=rows(ROOT/'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv')
c=rows(ROOT/'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv')
ix={r['cell_key']:r for r in c};j=[r for r in f if r['joint_flag']=='True'];fj=[r for r in j if r['cell_key'] in ix]
ck('1757-13-607-2 closure',(len(f),len(j),sum(r['cell_key'] in ix for r in f),len(fj))==(1757,13,607,2),'Direct joins of source tables')
ck('two Slenders pools',{r['registered_unit'] for r in fj}=={'Slenders_pool_Hashtag2','Slenders_pool_Hashtag4'} and all(r['cohort']=='Slenders2022' for r in fj),'one J in each pool')
by=Counter(r['cohort'] for r in f if r['cell_key'] in ix)
ck('cohort coverages',by=={'Lavillegrand2024':444,'Slenders2022':163},dict(by))
ref=rows(O/'tables/reference_availability.csv')
expected={'Slenders_pool_Hashtag2':{'J_vs_N':4,'J_vs_M':1,'J_vs_A':4},'Slenders_pool_Hashtag4':{'J_vs_N':22,'J_vs_M':9,'J_vs_A':15}}
for unit, ex in expected.items():
    z=[r for r in f if r['registered_unit']==unit and r['joint_flag']=='False' and r['cell_key'] in ix]
    n=sum(r['naive_Tcm_high']=='True' and r['checkpoint_context_high']=='False' for r in z)
    m=sum((r['memory_support_high']=='True' or r['GZMK_associated_high']=='True') and r['checkpoint_context_high']=='False' and r['activation_context_high']=='False' and r['IEG_stress_high']=='False' for r in z)
    a=sum(r['activation_context_high']=='True' and any(r[x]=='True' for x in ('memory_preservation_high','memory_support_high','GZMK_associated_high')) for r in z)
    ck('reference counts '+unit,{'J_vs_N':n,'J_vs_M':m,'J_vs_A':a}==ex and all(int(r['reference_ADT'])==ex[r['comparison']] for r in ref if r['unit']==unit),ex)
gate=rows(O/'tables/gate_checks.csv')
ck('3 failed comparison gates, other 2 pass',{r['gate'] for r in gate if r['passed']=='False'}=={'REFERENCE_N','REFERENCE_M','REFERENCE_A'} and sum(r['passed']=='True' for r in gate)==2,'No cutoff change')
pan=rows(ROOT/'results/tables/MA-L1_feature_inventory_v1.csv')
for lib,n in [('G3',43),('G4',43),('F7',42)]:
    markers={r['feature_id'] for r in pan if r['library']==lib and not r['feature_id'].startswith('Hashtag')}
    ck('panel '+lib,len(markers)==n and {'CD279','CD62L','CD127','Sca1','CD49d','CX3CR1','CD103'}<=markers,dict(nonHTO_features=len(markers)))
rr=json.loads((O/'remote_metadata_receipt.json').read_text())
ck('remote metadata only',rr['matrix_numeric_read'] is False and rr['host']=='staru06-server',dict(files=sum(len(r['raw_files']) for r in rr['libraries']),workers=rr['workers']))
summary=json.loads((O/'gate_summary.json').read_text())
ck('scientific F and stop',summary['evidence_grade']=='F' and summary['numerical_ADT_read'] is False and summary['identity_improved'] is False and summary['next'].startswith('STOP'),'No protein phenotype claim')
ck('no missing as zero',all(r['protein_zero_call']=='NA' and r['protein_result']=='NOT_EVALUATED_INPUT_GATE' for r in rows(O/'tables/joint13_availability.csv')),'All 13 phenotype results explicitly unassessed')
target=ROOT/'results/tables/MA-ID-ADT-01_controller_checks_v1.json'
with target.open('x',encoding='utf-8') as out:json.dump(dict(checks=checks,role='Controller finite recomputation, not blind external review'),out,indent=2,ensure_ascii=False)
print(json.dumps(dict(checks=len(checks),passed=all(r['pass_check'] for r in checks),artifacts=len(manifest['artifacts']))))
