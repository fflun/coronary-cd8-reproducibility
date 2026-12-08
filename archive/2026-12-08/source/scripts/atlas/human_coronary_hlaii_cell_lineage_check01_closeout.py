"""Package completed descriptive results; no scientific calculations."""
import csv,json,hashlib,shutil
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];TASK='HUMAN-CORONARY-HLAII-CELL-LINEAGE-CHECK-01';P=TASK+'_v1'
OUT=ROOT/'results/HUMAN_CORONARY_HLAII_CELL_LINEAGE_CHECK_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,x):
    assert not p.exists(),p
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
qa=json.loads((OUT/'independent_arithmetic_qa.json').read_text());assert qa['status']=='PASS'
receipt=json.loads((OUT/'numeric_complete.json').read_text());assert receipt['protected_inputs']==18
integrity=list(csv.DictReader((ROOT/'results/tables'/(P+'_input_integrity.csv')).open(encoding='utf-8-sig')))
assert all(sha(Path(r['path']))==r['sha256']==r['post_sha256'] for r in integrity)
report=ROOT/'reports'/(TASK+'_completion_v1.md');assert report.exists()
nb={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}},'cells':[{'cell_type':'markdown','metadata':{},'source':['# HLA-II lineage check: inspect existing results only\n','The frozen plan and full scripts are retained. This notebook reads the completed audit and never reruns scoring or clinical tests.\n','Core calculations: count CD3D/CD3E/TRAC detections, CD8A/B detections, and fixed alternative-lineage co-detections; summarize the existing four HLA genes. Exact code follows as a display-only cell.']},{'cell_type':'markdown','metadata':{},'source':['```python\n'+(ROOT/'scripts/atlas/human_coronary_hlaii_cell_lineage_check01.py').read_text(encoding='utf-8')+'\n```']},{'cell_type':'code','execution_count':None,'metadata':{},'outputs':[],'source':['from pathlib import Path\nimport json\n','result = Path("'+OUT.as_posix()+'")\n','qa = json.loads((result / "independent_arithmetic_qa.json").read_text(encoding="utf-8"))\n','print(qa["status"], qa["arithmetic_assertions"])\n','qa["source_details"]']} ]}
put(OUT/'inspection.ipynb',nb)
source={'schemaVersion':1,'items':[{'id':'hla-lineage','title':'HLA-II与T/CD8证据共现及跨样本覆盖','queries':[{'id':'cell-evidence','source':{'label':'冻结逐细胞导出及本次共现汇总','files':[P+'_cell_evidence.csv',P+'_source_evidence.csv',P+'_source_gene_contribution.csv'],'filters':['当前SNN_WORK_0与SNN_WORK_8','GSE198750三供者与GSE314596双状态工作样本','HLA-DRA/DRB1/DPA1/DPB1至少两项检出'],'caveats':['T/CD8共检出不是纯T或蛋白功能确证；未检出不等于非T。','状态差异具有样本异质性；T/CD8旁注配对子集中的HLA-DRB1平均差反向且小分母敏感。']},'summary':'GSE314596 HLA多基因细胞中T支持为1288/1407与333/339；T/CD8共现跨24个工作样本。GSE198750跨3供者出现但CD8检出更稀疏。'}]}]}
put(OUT/'sources.json',source)
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
    before=OUT/(name+'.before');after=OUT/(name+'.after');shutil.copy2(ROOT/name,after)
    admin.append({'name':name,'before_sha256':sha(before),'after_sha256':sha(after),'administrative_change':True,'scientific_input':False})
put(OUT/'administrative_changes.json',admin)
log=ROOT/'logs'/(P+'.log')
with log.open('a',encoding='utf-8') as f:f.write(datetime.now(timezone.utc).isoformat()+' INDEPENDENT_QA_PASS 12511 checks; 18 inputs unchanged; REPORT_COMPLETE; STOPPED\n')
sealed=log.with_suffix(log.suffix+'.sealed');assert not sealed.exists();shutil.copy2(log,sealed)
files=list((ROOT/'results/tables').glob(P+'_*.csv'))+list(OUT.glob('*'))+[report,ROOT/'reports/tasks'/(TASK+'_plan_v1.md'),log,sealed]+list((ROOT/'scripts/atlas').glob('human_coronary_hlaii_cell_lineage_check01*.py'))
manifest=ROOT/'results/tables'/(P+'_output_manifest.csv');assert not manifest.exists()
with manifest.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader()
    for p in sorted(set(files)):
        if p.is_file():w.writerow(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
rows=list(csv.DictReader(manifest.open(encoding='utf-8-sig')))
assert all((ROOT/r['path']).stat().st_size==int(r['bytes']) and sha(ROOT/r['path'])==r['sha256'] for r in rows)
print(json.dumps({'status':'CLOSEOUT_COMPLETE','manifest_rows':len(rows),'manifest_sha256':sha(manifest),'report':str(report)},ensure_ascii=False))
