"""Seal complete run02; preserve full failed parent run01; no new analysis."""
import csv,json,shutil,importlib.util,sys
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/MA_ID_TCR_B1_v1/run02'
sp=importlib.util.spec_from_file_location('b',ROOT/'scripts/governance/MA_ID_TCR_B1_executor_ir1_v1.py');b=importlib.util.module_from_spec(sp);sp.loader.exec_module(b)
assert not (RUN/'execution_seal.json').exists() and not (RUN/'error.log').exists()
post=[]
for r in b.read(RUN/'input_pre.csv'):
    p=Path(r['path']);sz=p.stat().st_size;h=b.sha(p);ok=sz==int(r['pre_bytes']) and h==r['pre_sha256'];b.ck('post '+str(p),ok,'integrity')
    post.append(dict(**r,post_bytes=sz,post_sha256=h,unchanged=ok,expected_snapshot_changed=r['expected_sha256']!=r['pre_sha256']))
b.write('input_pre_post.csv',post)
parent=[]
for r in b.read(ROOT/'results/MA_ID_TCR_B1_v1/run01/output_manifest.csv'):
    p=Path(r['path']);ok=p.stat().st_size==int(r['bytes']) and b.sha(p)==r['sha256'];b.ck('parent preservation '+str(p),ok,'integrity');parent.append(dict(**r,preserved=ok))
b.write('ir1_parent_run01_preservation.csv',parent)
allchecks=[]
for name in ['stage_qc.csv','analysis_qc.csv','independent_QA.csv']:
    rr=b.read(RUN/name);assert rr and all(b.tri(r['passed']) is True for r in rr),name
    allchecks.extend(dict(source=name,**r) for r in rr)
allchecks.extend(dict(source='final_integrity',**r) for r in b.CHECKS)
b.write('qc_checks.csv',allchecks)
b.write('execution_parameters.csv',[dict(parameter='runtime',value=sys.version),dict(parameter='execution',value='local serial CPU<=2; internal threads1; planned memory<=2GB; no server'),dict(parameter='randomness',value='NONE; no random algorithm or optimization'),dict(parameter='record_number',value='CSV parsed record; header1; data start2'),dict(parameter='predefined views',value=15),dict(parameter='scientific changes',value='NONE'),dict(parameter='read scope',value='5 authorized ZIP members; 961 rows; no new expression/human/RDS/ADT; code/log declaration not OS-level forensic audit'),dict(parameter='figures',value='0; complete tables suffice per frozen task; no empty figure generation')])
b.log('EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW; TECHNICAL PASS / NO ADDITIONAL TARGET DISCRIMINATION; STOP. TARGET_IDENTITY NOT_ESTABLISHED; TPEX_READY FALSE.')
shutil.copyfile(RUN/'active.log',RUN/'sealed.log')
scripts=[ROOT/'scripts/governance'/n for n in ['MA_ID_TCR_B1_executor_ir1_v1.py','MA_ID_TCR_B1_ir1_checks_v1.py','MA_ID_TCR_B1_ir1_analysis_v1.py','MA_ID_TCR_B1_ir1_independent_QA_v1.py','MA_ID_TCR_B1_ir1_seal_v1.py']]
(RUN/'scripts').mkdir(exist_ok=False)
for p in scripts:shutil.copyfile(p,RUN/'scripts'/p.name)
report=ROOT/'reports/MA-ID-TCR-B1-IR1_executor_evidence_v1.md'
files=sorted(p for p in RUN.rglob('*') if p.is_file())+scripts+[report]
records=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=b.sha(p)) for p in files]
b.write('output_manifest.csv',records);mp=RUN/'output_manifest.csv'
seal=dict(task='MA-ID-TCR-B1-IR1',parent_scientific_task='MA-ID-TCR-B1',utc=datetime.now(timezone.utc).isoformat(),implementation_status='IR1 IMPLEMENTATION PASS',executor_status='TECHNICAL PASS / NO ADDITIONAL TARGET DISCRIMINATION',completion='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',output_records=len(records),manifest_path=str(mp),manifest_bytes=mp.stat().st_size,manifest_sha256=b.sha(mp),QC_pass=True,QC_assertions=len(allchecks),input_pre_post_records=len(post),input_unique_paths=len({r['path'] for r in post}),all_input_post_unchanged=True,parent_run01_artifacts_preserved=len(parent),TARGET_IDENTITY='NOT_ESTABLISHED',TPEX_READY=False,scientific_acceptance=False,downstream_started=False)
with (RUN/'execution_seal.json').open('x',encoding='utf-8') as f:json.dump(seal,f,ensure_ascii=False,indent=2)
for r in records:assert b.sha(Path(r['path']))==r['sha256'] and Path(r['path']).stat().st_size==r['bytes']
print(json.dumps(seal,ensure_ascii=False))
