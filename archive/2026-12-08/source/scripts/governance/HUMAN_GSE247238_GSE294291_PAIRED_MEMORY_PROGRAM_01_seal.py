"""Seal existing artifacts only. No expression access, scoring, or models."""
from pathlib import Path
import csv,json,hashlib,datetime,ast,shutil
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE247238-GSE294291-PAIRED-MEMORY-PROGRAM-01'
RUN=ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_MEMORY_PROGRAM_01_v1/run01'
TP=ROOT/'results/tables'; PRE=TASK+'_v1_'
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(8388608),b''): h.update(b)
    return h.hexdigest()
def rec(p): return {'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p)}
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def dump(p,obj): p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def tab(p,rs):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
assert not (RUN/'completion_receipt.json').exists(),'already sealed'
qa=json.loads((RUN/'independent_numeric_verification.json').read_text(encoding='utf-8'))
assert qa['status']=='PASS' and qa['n_fail']==0
for r in qa['inputs']:
    p=ROOT/r['path']; assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
freeze=json.loads((TP/(TASK+'_design_freeze_v1.json')).read_text(encoding='utf-8-sig'))
integrity=[]
for r in [freeze['taskbook'],freeze['specification']]+freeze['scientific_and_provenance_inputs']:
    p=Path(r['path']); ok=p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
    assert ok,p
    integrity.append({**rec(p),'expected_sha256':r['sha256'],'match':ok})
tab(TP/(PRE+'input_integrity_final.csv'),integrity)
expected={'cell_memory_scores':799,'calculation_membership':799,'gene_map':8,'denominator_spot_checks':20,'patient_tissue_summary':10,'gene_detection_context':160,'paired_primary':5,'sensitivity':80,'sensitivity_summary':16,'leave_one_gene_out':40,'gene_omission_summary':8,'fixed_depth_bounds':5,'interpretation':8}
checks=[]
for name,n in expected.items():
    rs=rows(TP/(PRE+name+'.csv'));assert len(rs)==n,(name,len(rs),n)
    checks.append({'check':'rows_'+name,'status':'PASS','detail':str(n)})
numeric=json.loads((RUN/'numeric_stages_complete.json').read_text(encoding='utf-8'))
assert sha(RUN/'executed_numeric_code.py')==numeric['code']['sha256']
main=ROOT/'scripts/governance/HUMAN_GSE247238_GSE294291_PAIRED_MEMORY_PROGRAM_01.py'
def without_plot(p):
    tree=ast.parse(p.read_text(encoding='utf-8'));tree.body=[n for n in tree.body if not(isinstance(n,ast.FunctionDef) and n.name=='plots')]
    return ast.dump(tree,include_attributes=False)
assert without_plot(main)==without_plot(RUN/'executed_numeric_code.py')
checks.extend([{'check':'input_preservation','status':'PASS','detail':'16/16 current bytes and SHA match frozen inputs'}, {'check':'independent_arithmetic','status':'PASS','detail':'33782/33782; no source matrix reread'}, {'check':'numeric_code_snapshot','status':'PASS','detail':'Exact executed hash; current code differs only in plots function'}, {'check':'small_n','status':'LIMITATION','detail':'5 independent patient pairs; no inferential tests'}, {'check':'low_detection','status':'LIMITATION','detail':'6/10 tissue median scores zero'}, {'check':'direction','status':'LIMITATION','detail':'1 positive, 2 negative, 2 zero; no consistent patient direction'}])
tab(TP/(PRE+'qc_checks.csv'),checks)
visual={'reviewed_at_utc':now(),'method':'Main agent inspected both PNG renders with view_image and read plotted CSV values','figures':2,'status':'PASS_WITH_OVERLAP_EXPLICITLY_LABELLED','notes':['CAR9/CAR10 zero lines overlap and are explicitly disclosed; all 5 patient legends retained','Sensitivity includes same-patient baselines and NA; no confidence intervals implied','PDF exports share the same matplotlib figures; PDF pages not separately rendered'],'no_numerical_recalculation_for_layout':True}
dump(RUN/'visual_qa.json',visual)
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
    before=RUN/(name+'.pre_execution');after=ROOT/name
    shutil.copyfile(after,RUN/(name+'.post_execution'))
    admin.append({'file':name,'before':rec(before),'after':rec(after),'change':'Authorized current-task completion entry; prior history retained; not scientific input drift'})
dump(RUN/'administrative_change_record.json',admin)
receipt={'utc':now(),'task':TASK,'status':'COMPLETE / EXPLORATORY PAIRED MEMORY DESCRIPTION / AWAITING REVIEW / STOPPED','numeric_status':'COMPLETE','patients':5,'cells':799,'input_protection':'16/16','independent_checks':33782,'independent_failures':0,'scientific_conclusion':'HETEROGENEOUS_AND_LOW_DETECTION_LIMITED_NOT_BIOLOGICAL_NULL','further_scientific_execution_authorized':False,'numeric_code':rec(RUN/'executed_numeric_code.py'),'render_code':rec(main)}
dump(RUN/'completion_receipt.json',receipt)
with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:
    f.write(json.dumps({'utc':now(),'event':'PACKAGE_COMPLETE_STOP','qa':'PASS','scope_expanded':False},ensure_ascii=False)+'\n')
log=ROOT/'logs'/f'{TASK}.log';sealed=ROOT/'logs'/f'{TASK}.log.sealed'
assert not log.exists() and not sealed.exists()
shutil.copyfile(RUN/'execution.jsonl',log);shutil.copyfile(log,sealed)
assert sha(log)==sha(sealed)
artifacts=sorted([p for p in RUN.rglob('*') if p.is_file()]+list(TP.glob(PRE+'*.csv'))+list((ROOT/'results/figures').glob(PRE+'*'))+[ROOT/'reports'/f'{TASK}_executor_evidence_v1.md',main,ROOT/'scripts/governance/HUMAN_GSE247238_GSE294291_PAIRED_MEMORY_PROGRAM_01_independent_verify.py',Path(__file__).resolve(),log,sealed])
assert len(artifacts)==len(set(artifacts))
manifest=TP/(PRE+'output_manifest.csv')
assert manifest not in artifacts
tab(manifest,[rec(p) for p in artifacts])
written=rows(manifest)
for r in written:
    p=ROOT/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256']
print(json.dumps({'status':'SEALED','manifest':str(manifest),'artifacts_verified':len(written),'manifest_sha256':sha(manifest),'frozen_inputs':len(integrity)},ensure_ascii=False))
