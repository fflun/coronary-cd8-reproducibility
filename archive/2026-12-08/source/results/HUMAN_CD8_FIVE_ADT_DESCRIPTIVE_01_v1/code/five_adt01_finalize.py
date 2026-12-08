"""Seal verified delivery, retain blocked history, update administrative status only."""
from pathlib import Path
import json,hashlib,datetime,shutil,re
import pandas as pd
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p):return json.loads((W/p).read_text(encoding='utf-8'))
def put(n,x):(W/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
assert not (W/'DELIVERY_MANIFEST.json').exists(),'Already finalized; inspect instead of duplicating'
assert js('receipts/FINAL_QA.json')['status']=='PASS'
assert js('adt/exit.json')['exit']==0 and js('adt/COMPLETE.json')['status']=='COMPLETE'
assert len(list((W/'figures').glob('*.png')))==len(list((W/'figures').glob('*.pdf')))==5
protected=js('inputs/PROTECTED_HASHES.json')
assert all(sha(R/p)==h for p,h in protected.items())
source=pd.read_csv(W/'inputs/FINAL_READ_SOURCE_MANIFEST.csv')
assert all(sha(R/t.path)==t.sha256 for t in source.itertuples())
past=js('history/PARTIAL_BLOCKED_20261019/PARTIAL_DELIVERY_MANIFEST.json')
frozen=[]
for t in past['files']:
 if t['path'] in ['inputs/RUN_CONFIG.json','inputs/ADT_FORMAL_MEMBERSHIPS.csv','inputs/ADT_TARGET_UNION.csv']:
  assert sha(W/t['path'])==t['sha256'];frozen.append(dict(path=t['path'],sha256=t['sha256'],unchanged=True))
assert len(frozen)==3;put('receipts/FROZEN_SCIENTIFIC_INPUTS_FINAL.json',frozen)
page=(W/'INDEX.html').read_text(encoding='utf-8');targets=re.findall(r'(?:href|src)="([^"]+)"',page)
assert all((W/p).is_file() for p in targets)
note='''## 当前完成：2026-10-19 GSE314596五蛋白描述性任务

用户要求继续检查执行环境并在恢复后完成原任务。正式require_escalated批准已通过：默认网络受限沙箱解析失败，沙箱外同域名DNS/SSH成功。确认远端无原任务后，独立合成预检通过并只启动一次五ADT导出；无网络/安全设置修改，无IP替代。先前DNS阻断已解除，原日志和STOP保留为历史。

已验证：1697唯一细胞/1745成员/48交集，固定五蛋白共8485行；源ADT SHA前后一致，270分母最大差3.9e-14。240组别描述、120有效患者配对、10背景汇总及5PNG/5PDF完成；2595项数值/来源QA与实际图像检查PASS；236旧文件及18登记读取源SHA不变。原58文件局部交付完整归档；科学输入不变，行政版本单独记录。

已验证描述：CD69两背景患者CLR Δ中位数−0.155677/−0.281088（11/16、6/8负）；HLA-DR多数中位数为0，不能验证RNA下降；pan-HLA-I和CD74不一致下降；CD38仅TR_Tcm中位Δ为负，RNA输出缺失保留NA。没有新的P/q、门控、RNA模型、评分或队列；两背景同一队列，不是独立外验。

待验证：实际呈递/刺激反应/IFNγ分泌及因果机制。计划：交统筹审阅，不自动下一阶段。连接无剩余阻断，模型/思考/fast设置未变。

[完整入口](results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1/INDEX.html) · [一页结果](results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1/reports/ONE_PAGE.md) · [联网解决证据](results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1/reports/CONNECTION_RESOLUTION.md)。EXECUTION COMPLETE / QC PASS / AWAITING REVIEW。

'''
changes=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=R/name;before=p.read_bytes();snap=W/'inputs'/('ADMIN_BEFORE_COMPLETE_'+name);assert not snap.exists();snap.write_bytes(before)
 old=before.decode('utf-8-sig');p.write_text(note+old if name=='PROJECT_CURRENT.md' else old+'\n\n'+note,encoding='utf-8')
 changes.append(dict(path=name,before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=sha(p),snapshot=snap.relative_to(W).as_posix(),classification='authorized administrative status update; not scientific-input drift'))
put('receipts/ADMIN_COMPLETION_UPDATE.json',changes)
receipt=dict(status='EXECUTION_COMPLETE_QC_PASS_AWAITING_REVIEW',completed_utc=stamp,scope='GSE314596 frozen RNA_P16 and PROTEIN_TR_TCM five-protein description only',DNS_approval='GRANTED_EXECUTED_SUCCESS',SSH_restored=True,scientific_input_changes=0,ADT_source_sha_before_after=js('adt/COMPLETE.json')['source_sha256_before'],export_sha256=js('adt/COMPLETE.json')['result_sha256'],export_cells=1697,export_rows=8485,formal_export_launches=1,patient_arm_rows=240,valid_patient_protein_pairs=120,background_protein_summaries=10,PNG=5,PDF=5,actual_visual_review='PASS five PNG and five rendered PDF',numeric_source_QA_checks=2595,protected_old_files_unchanged=len(protected),registered_read_sources_unchanged=len(source),historical_partial_files_preserved=58,new_tests=0,new_RNA_models=0,new_gate=0,new_scores=0,new_cohorts=0,new_packages=0,remaining_execution_blockers=[],limitations=['descriptive only','two backgrounds from same cohort, 48-cell overlap','surface markers do not establish IFN production or function','CD38 unavailable in matched existing RNA outputs','surface HLA-DR medians mostly zero; not absence of all expression'],model_settings_changed=False)
put('COMPLETE.json',receipt)
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
files=[dict(path=p.relative_to(W).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(W.rglob('*')) if p.is_file() and p.name!='DELIVERY_MANIFEST.json']
put('DELIVERY_MANIFEST.json',dict(status=receipt['status'],completed_utc=stamp,files=files))
assert all(sha(W/t['path'])==t['sha256'] for t in files)
print(json.dumps(dict(status=receipt['status'],files=len(files),manifest_sha256=sha(W/'DELIVERY_MANIFEST.json'),source_sha=receipt['ADT_source_sha_before_after'],QA=2595,remaining_blockers=0)))
