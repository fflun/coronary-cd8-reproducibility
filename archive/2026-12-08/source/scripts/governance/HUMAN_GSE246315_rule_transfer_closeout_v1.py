"""Administrative evidence packaging only. No expression loading or scoring."""
import csv,hashlib,json,shutil
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01'
WORK=ROOT/'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01'
TAB=ROOT/'results/tables'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()
def js(p,obj):p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def readj(p):return json.loads(p.read_text(encoding='utf-8-sig'))
assert not (WORK/'delivery_closed.json').exists(),'No repeated closeout'
end=readj(WORK/'execution_terminal.json');qa=readj(WORK/'delivery_numeric_QA.json');visual=readj(WORK/'visual_QA.json')
assert end['no_DE'] and end['QA_FAIL']==0 and qa['all_PASS'] and all(r['PASS'] for r in visual['figures'])
assert (ROOT/f'reports/{TASK}_executor_evidence_v1.md').exists()
freeze=readj(TAB/f'{TASK}_design_freeze_v1.json')
for row in freeze['scientific_inputs']+freeze['artifacts']:
    assert sha(ROOT/row['path'])==row['sha256'],row['path']
for name in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/name,WORK/(name+'.after'))
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
    admin.append({'path':name,'before_sha256':sha(WORK/(name+'.before')),'after_sha256':sha(WORK/(name+'.after')),'semantic':'AUTHORIZED_ADMINISTRATIVE_STATUS_UPDATE_NOT_SCIENTIFIC_INPUT_DRIFT','historical_snapshot_preserved':True})
js(WORK/'administrative_status_changes.json',admin)
receipt={'schemaVersion':1,'items':[{'id':'paired-readiness','title':'8位患者具备主比较准备度，7位具备U参照敏感性准备度','queries':[{'id':'readiness-evidence','summary':'按冻结5/10/6规则及同患者同作者IL7R背景建立比较；没有运行差异检验。','source':{'label':'本次执行与独立readback结果','files':[f'{TASK}_patient_comparison_readiness_v1.csv',f'{TASK}_depth_balance_v1.csv',f'{TASK}_executor_evidence_v1.md'],'caveats':['作者IL7R背景不是原C1的严格复制。','范围重叠不等于深度分布完全平衡。','这是比较准备度，不是19基因差异复现或Tpex身份验证。']},'columns':['comparison','patients','candidate','reference','candidate_depth_range'],'rows':[{'comparison':'主A+B vs C+U','patients':8,'candidate':1578,'reference':636,'candidate_depth_range':1520},{'comparison':'敏感性A+B vs U','patients':7,'candidate':1550,'reference':605,'candidate_depth_range':1471}]}]}]}
js(WORK/'sources_receipt.json',receipt)
# Small inspection-only notebook: no scientific stage commands, no raw matrix reads.
code="from pathlib import Path\nimport pandas as pd\nproject = Path.cwd()\nif not (project / 'PROJECT_CURRENT.md').exists():\n    project = next(p for p in project.parents if (p / 'PROJECT_CURRENT.md').exists())\nprefix = 'HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01'\ncoverage = pd.read_csv(project / 'results/tables' / f'{prefix}_patient_comparison_readiness_v1.csv')\nprint(coverage[['gsm','contrast','n_candidate','n_reference','eligible','candidate_after_depth']].to_string(index=False))\n"
nb={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}},'cells':[{'id':'scope','cell_type':'markdown','metadata':{},'source':['# Read-only evidence inspection\n','No scoring, differential testing or raw expression reading. The executed scientific implementation is scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py; independent readback QA is in the delivery script.']},{'id':'coverage','cell_type':'code','metadata':{},'execution_count':None,'outputs':[],'source':code.splitlines(keepends=True)}]}
js(WORK/'readback_companion.ipynb',nb)
with (WORK/'execution.log').open('a',encoding='utf-8') as f:
    f.write(datetime.now(timezone.utc).isoformat()+' DELIVERY COMPLETE: independent readback 3424 PASS; two figures visually checked; administrative statuses updated with snapshots. STOP; no DE.\n')
shutil.copy2(WORK/'execution.log',WORK/'execution.log.sealed')
shutil.copy2(WORK/'execution.log',ROOT/f'logs/{TASK}.log')
shutil.copy2(WORK/'execution.log.sealed',ROOT/f'logs/{TASK}.log.sealed')
js(WORK/'delivery_closed.json',{'at':datetime.now(timezone.utc).isoformat(),'verdict':end['verdict'],'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED','numeric_QA':qa['checks'],'visual_QA':2,'scientific_analysis_after_readiness':False,'execution_script_sha256':sha(ROOT/'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py')})
manifest=TAB/f'{TASK}_output_manifest_v1.csv'
files=set(WORK.rglob('*'))
files.update(p for p in TAB.glob(f'{TASK}_*') if 'output_manifest' not in p.name)
files.update((ROOT/'results/figures').glob(f'{TASK}_*'))
files.update([ROOT/f'reports/{TASK}_executor_evidence_v1.md',ROOT/f'reports/tasks/{TASK}_executor_task_v1.md',ROOT/f'logs/{TASK}.log',ROOT/f'logs/{TASK}.log.sealed',Path(__file__)])
files.update((ROOT/'scripts/atlas').glob('HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01*'))
records=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(files) if p.is_file()]
with manifest.open('w',newline='',encoding='utf-8-sig') as f:
    writer=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);writer.writeheader();writer.writerows(records)
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in records)
js(TAB/f'{TASK}_output_manifest_verification_v1.json',{'at':datetime.now(timezone.utc).isoformat(),'manifest_sha256':sha(manifest),'records':len(records),'all_bytes_and_sha256_match':True,'excludes_self_and_this_receipt':True})
print(json.dumps({'manifest_records':len(records),'all_verified':True,'verdict':end['verdict'],'manifest_sha256':sha(manifest)},indent=2))
