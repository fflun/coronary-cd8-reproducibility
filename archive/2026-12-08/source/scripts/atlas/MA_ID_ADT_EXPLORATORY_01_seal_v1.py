"""Seal authorized descriptive task; no next-stage dispatch or input mutation."""
import json,shutil
from pathlib import Path
from datetime import datetime,timezone
from MA_ID_ADT_EXPLORATORY_01_prepare_v1 import ROOT,RUN,read,write,sha,tr
T=RUN/'tables';assert not (RUN/'execution_seal.json').exists()
post=[]
for r in read(T/'input_pre.csv'):
    p=Path(r['path']);h=sha(p);sz=p.stat().st_size;ok=h==r['sha256'] and sz==int(r['bytes']);assert ok,str(p)
    post.append(dict(**r,post_bytes=sz,post_sha256=h,unchanged=ok))
write(T/'input_pre_post.csv',post)
remote=RUN/'remote'
for r in json.loads((remote/'output_manifest.json').read_text()):assert sha(remote/r['name'])==r['sha256'] and (remote/r['name']).stat().st_size==r['bytes']
assert all(tr(r['unchanged']) is True for r in read(remote/'raw_pre_post.csv'))
qc=[]
for name in ['preflight_QC.csv','analysis_QC.csv','independent_QA.csv','final_formula_QA.csv']:
    rr=read(T/name);assert rr and all(tr(r['passed']) is True for r in rr);qc.extend(dict(source=name,**r) for r in rr)
write(T/'QC_summary.csv',[dict(source=n,checks=sum(r['source']==n for r in qc),passed=True,interpretation='software assertions not independent biological evidence') for n in sorted({r['source'] for r in qc})])
write(T/'figure_visual_QA.csv',[dict(figure=f,inspected=True,status='PASS_WITH_EXPLICIT_NA_AND_SAMPLE_SIZE',scope='actual PNG inspection; no significance stars/CI; source/library/pool/number present') for f in ['protein_combination_heatmap.png','joint2_case_panel.png']])
write(T/'transport_execution_audit.csv',[dict(event='initial staging',result='one connection-closed message; successful SCP independently verified controlhash',numerical_task_restarted=False),dict(event='output retrieval',result='first SCP connection closed; second same-directory transfer succeeded; all remote output hashes verified',numerical_task_restarted=False),dict(event='resources',result='live shared load~87;1worker internal1thread per task permission;3libraries sequential',numerical_task_restarted=False)])
with (RUN/'logs/active.log').open('a',encoding='utf-8') as f:f.write(datetime.now(timezone.utc).isoformat()+' Completed all evaluable same-pool comparisons and NA rows; local descriptive clue only; TARGET_IDENTITY NOT_ESTABLISHED; TPEX_READY FALSE. EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW. STOP.\n')
shutil.copyfile(RUN/'logs/active.log',RUN/'logs/sealed.log')
names=['prepare_v1.py','remote_v1.py','analyze_v1.py','figures_QA_v1.py','final_checks_v1.py','seal_v1.py'];scripts=[ROOT/'scripts/atlas'/('MA_ID_ADT_EXPLORATORY_01_'+n) for n in names];(RUN/'scripts').mkdir(exist_ok=False)
for p in scripts:shutil.copyfile(p,RUN/'scripts'/p.name)
report=ROOT/'reports/MA-ID-ADT-EXPLORATORY-01_executor_evidence_v1.md'
records=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(RUN.rglob('*')) if p.is_file()]
records += [dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=sha(p)) for p in scripts+[report]]
write(RUN/'output_manifest.csv',records);mp=RUN/'output_manifest.csv'
seal=dict(task='MA-ID-ADT-EXPLORATORY-01',utc=datetime.now(timezone.utc).isoformat(),executor_status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',proposed_technical_status='PASS_WITH_DESCRIPTIVE_LIMITATIONS',TARGET_IDENTITY='NOT_ESTABLISHED',TPEX_READY=False,scientific_acceptance=False,local_input_records=len(post),raw_remote_inputs_unchanged=9,output_files=len(records),QC_assertions=len(qc),manifest_path=str(mp),manifest_bytes=mp.stat().st_size,manifest_sha256=sha(mp),membership_changed=False,STATUS_changed=False,downstream_started=False)
with (RUN/'execution_seal.json').open('x',encoding='utf-8') as f:json.dump(seal,f,ensure_ascii=False,indent=2)
for r in records:assert sha(r['path'])==r['sha256'] and Path(r['path']).stat().st_size==r['bytes']
print(json.dumps(seal,ensure_ascii=False))
