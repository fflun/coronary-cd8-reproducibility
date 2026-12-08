"""Seal completed available-resource outputs; never starts scientific computation."""
import csv,hashlib,json,shutil
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01'
T=ROOT/'results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01'
F=ROOT/'results/figures/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01'
REPORT=ROOT/'reports/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_executor_evidence.md'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert json.loads((RUN/'remote/exit.json').read_text())['exit_code']==0
assert json.loads((RUN/'remote/numeric_complete.json').read_text())['KEGG_available'] is False
qa=json.loads((RUN/'local_QA_receipt.json').read_text())
assert qa['status']=='PASS'
assert json.loads((RUN/'visual_QA.json').read_text())['status']=='PASS'
assert REPORT.exists() and REPORT.stat().st_size>1000
assert not (RUN/'execution_complete.json').exists(),'Already sealed; review existing receipt'
log=ROOT/'logs/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01.log'
sealed=log.with_suffix('.log.sealed')
assert not log.exists() and not sealed.exists()
parts=['HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01\nAvailable-resource execution evidence; KEGG NOT EVALUATED.\n']
for name in ['environment_stdout.log','environment_stderr.log','preflight_stdout.log','preflight_stderr.log','preflight_resume_stdout.log','preflight_resume_stderr.log','compute_stdout.log','compute_stderr.log']:
 p=RUN/'remote'/name
 if p.exists():parts.append('\n### '+name+'\n'+p.read_text(errors='replace'))
log.write_text(''.join(parts),encoding='utf-8');shutil.copy2(log,sealed)
assert sha(log)==sha(sealed)
receipt={'status':'AVAILABLE_RESOURCE_EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW','DE':'COMPLETE_4_FIXED_COMPARISONS','GO':'COMPLETE_6_DIRECTION_ONTOLOGY_FAMILIES','KEGG':'NOT_EVALUATED_RESOURCE_UNAVAILABLE_TWO_TIMEOUTS','scientific_model_restarts':0,'new_scoring':False,'membership_changed':False,'disease_comparison':False,'report':str(REPORT.relative_to(ROOT)),'report_sha256':sha(REPORT),'log_sha256':sha(log),'local_QA_checks':qa['checks'],'time_utc':datetime.now(timezone.utc).isoformat()}
(RUN/'execution_complete.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
paths=set(T.glob('*.csv'))|set(F.glob('*'))|set((RUN/'remote').glob('*'))|set((RUN/'inputs').glob('*'))|set(ROOT.glob('scripts/atlas/HUMAN_CD8_LUO_function*'))
paths|={REPORT,log,sealed,RUN/'execution_complete.json',RUN/'local_QA_receipt.json',RUN/'visual_QA.json',RUN/'collect01_result.json',RUN/'authorization.json',ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md'}
paths|=set((RUN/'logs').rglob('*'))
rows=[]
for p in sorted(paths):
 if p.is_file():rows.append({'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p),'scope':'administrative_snapshot' if p.name in ['PROJECT_CURRENT.md','STATUS.md'] else 'task_evidence'})
out=T/'output_manifest.csv'
with out.open('w',encoding='utf-8',newline='') as h:
 w=csv.DictWriter(h,fieldnames=['path','bytes','sha256','scope']);w.writeheader();w.writerows(rows)
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in rows)
(RUN/'manifest_validation.json').write_text(json.dumps({'status':'PASS','files':len(rows),'manifest_sha256':sha(out),'excluded_self':True},indent=2))
print(json.dumps(receipt,ensure_ascii=False));print('MANIFEST PASS',len(rows),sha(out))
