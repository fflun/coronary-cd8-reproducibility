from pathlib import Path
import json,datetime,shutil,subprocess,hashlib
import pandas as pd
from g314596_adt_control import W,ROOT,sha,put
from g314596_adt_local_run import RS,env
assert json.loads((W/'receipts/independent_verification.json').read_text())['status']=='PASS'
assert pd.read_csv(W/'tables/independent_interval_checks.csv').PASS.all()
for scope,n in [('full_cd8',13330),('cluster6',1435)]:
 for name,status in [('summary_complete.json','SUMMARY_COMPLETE'),('additional_complete.json','ADDITIONAL_COMPLETE'),('figures_complete.json','FIGURES_COMPLETE')]:
  q=json.loads((W/'tables'/scope/name).read_text());assert q['status']==status
 assert json.loads((W/'tables'/scope/'summary_complete.json').read_text())['n_cells']==n
# Read/parse only: no analysis restart.
scripts=[p for p in (W/'code').glob('adt_*.R')]
code=';'.join("invisible(parse('"+p.as_posix()+"'))" for p in scripts)+";cat('ALL_CURRENT_R_SCRIPTS_PARSE_PASS\\n')"
p=subprocess.run([RS,'--vanilla','-e',code],env=env,capture_output=True,text=True);assert p.returncode==0,p.stderr
put(W/'receipts/final_syntax_check.json',dict(exit=p.returncode,stdout=p.stdout,scripts=[x.name for x in scripts]))
for p in Path(__file__).parent.glob('g314596_adt_*.py'):
 q=W/'code'/p.name
 if not q.exists():shutil.copy2(p,q)
 else:assert q.read_bytes()==p.read_bytes()
put(W/'receipts/visual_QA.json',dict(status='PASS',reviewed=['full_cd8 and cluster6 ABCU_protein_preview.png','full_cd8 patient RNA/protein heatmap page2','full_cd8 scheme composition page6'],pdfs=14,pages=int(pd.read_csv(W/'tables/pdf_inventory.csv').pages.sum()),limitations=['One T1079 zero-bandwidth contour omitted; original data points and gates retained','All patient means available in CSV; per-feature heatmap scales differ']))
validation=json.loads((W/'receipts/independent_verification.json').read_text())
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
put(W/'FINAL_COMPLETION.json',dict(task='HUMAN-GSE314596-ADT-RNA-01',status='THREE_AUTHORIZED_STEPS_COMPLETE',utc=now,frozen_full_CD8=13330,patients=26,cluster6=1435,independent_validation=validation,interval_check='PASS',protected_frozen_sources='PASS',failed_attempts_retained=True,recovered=['CSV boolean mapping','full summary trailing parse after concurrent script edit; complete outputs independently checked','one KDE contour rendering','pandas3 StringArray indexing in verification only','nearzero CSV rounding sign diagnostic'],current_blockers=[],remaining_scientific_limitations=['Model gates are not biological positivity validation','Vallejo unresolved target cells retained','24/26 primary upper splits are operational medians','Cluster6 results do not substitute full CD8; no identity/causal inference'],stop_after_step3=True))
with (W/'reports/IMPLEMENTATION_AND_VALIDATION.md').open('a',encoding='utf8') as h:
 h.write('\n最终核验：61项独立Python检查通过；238670个RNA程序值最大误差6.661338147750939e-16。两scope全部患者比较的闭式t/CI/P核验通过（full5859项、cluster6有限5847项），最大误差1.33892896769794e-13。当前R脚本全部语法通过。Python3/pandas3核验首次遇StringArray列索引接口错误，改为普通list后完成，未修改科学结果。14个PDF共'+str(int(pd.read_csv(W/'tables/pdf_inventory.csv').pages.sum()))+'页，PNG/选定PDF页视觉检查通过。\n')
with (W/'README.md').open('a',encoding='utf8') as h:h.write('\n最终状态：`FINAL_COMPLETION.json` = THREE_AUTHORIZED_STEPS_COMPLETE；61项Python核验、两scope闭式区间核验与当前脚本语法检查通过。当前无未解决执行阻碍。\n')
manifest=[]
for p in sorted(W.rglob('*')):
 if p.is_file() and p.name!='DELIVERY_MANIFEST.json':manifest.append(dict(path=str(p.relative_to(W)),bytes=p.stat().st_size,sha256=sha(p)))
put(W/'DELIVERY_MANIFEST.json',dict(task='HUMAN-GSE314596-ADT-RNA-01',utc=now,files=manifest))
print('SEALED',len(manifest),'FILES',sum(x['bytes'] for x in manifest),'BYTES',sha(W/'DELIVERY_MANIFEST.json'))
