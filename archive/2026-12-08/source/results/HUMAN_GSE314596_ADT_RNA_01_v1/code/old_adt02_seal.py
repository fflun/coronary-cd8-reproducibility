from pathlib import Path
import json,hashlib,datetime,shutil,zipfile,pandas as pd,numpy as np
root=Path('C:/Users/CYZ20/Documents/单细胞测序');run=root/'results/HUMAN_CD8_ADT_CAI_02_v1';base=Path(__file__).parent
src=run/'sources';tree=json.loads((src/'ThresholdR_tree.json').read_text());rows=[]
for n in tree['tree']:
 if n['path'].startswith('R/') and n['path'].endswith('.R'):
  p=src/('ThresholdR_'+n['path'].replace('/','_'))
  if p.exists():
   b=p.read_bytes();h=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest();rows.append(dict(path=n['path'],git_blob_sha1=n['sha'],actual_sha1=h,identical=h==n['sha']))
assert len(rows)==5 and all(r['identical'] for r in rows),rows
pd.DataFrame(rows).to_csv(run/'checks/official_ThresholdR_source_identity.csv',index=False)
trans=pd.read_csv(run/'tables/cell_ADT_threshold_transforms.csv.gz')
assert trans.loc[~trans.usable_model_gate,'transformed'].isna().all()
assert (trans.loc[trans.usable_model_gate,'transformed']>=0).all()
for key,d in trans.groupby(['cell_key','patient','marker','method','k','kind']):assert len(d)==1
# Complete stage receipt and administrative status. Frozen science inputs are untouched.
receipt=dict(task='HUMAN-CD8-ADT-CAI-02',status='EXECUTION_COMPLETE_INDEPENDENT_QC_PASS',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),target_cells=1326,patients=6,host='local',server_preference_checked=True,all_patient_exit_codes_zero=True,independent_checks=178,official_source_identity_checks=5,all_46_frozen_inputs_unchanged=True,pdf_pages=75,remaining_blockers=[],limitations=['model gates not validated negativity','Vallejo paired gates only one patient','no Tpex or terminal identity assignment'],report='HUMAN-CD8-ADT-CAI-02_evidence_report_v1.md')
(run/'COMPLETION.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copy2(base/'adt02_seal.py',run/'scripts/adt02_seal.py')
qa=dict(status='PASS_AFTER_LAYOUT_FIX',checked=['01_all_thresholds_on_PD1_CD127 first page','04_Cai_style_four_ADT_and_paired_RNA primary scheme page','primary_gates_preview'],repairs=['legend placed in dedicated panel','boxplots show full observed range, including sparse RNA nonzero points'],no_numerical_changes=True)
(run/'checks/visual_QA.json').write_text(json.dumps(qa,indent=2),encoding='utf-8')
note='''\n## 当前完成：2026-10-16 HUMAN-CD8-ADT-CAI-02\n\n- 已执行冻结GSE253902 L_clear CD8 1326细胞/6患者的ThresholdR与Vallejo门控、四实测ADT/配对RNA、10旧轴及8冻结发现集程序；2 worker×1线程，本地完成。已按用户服务器优先偏好只读核实服务器：本队列表达缺失且四项关键依赖缺失，本地数据及合成预检完整，未在两处重复启动。\n- ThresholdR主门覆盖1326；Vallejo同时可用PD1/CD127门仅carotid_10的173细胞，其余1153保留未解决。int/high额外组合166，未硬并入五类。主方案int/low vs high/low的CD38、CD95及memory/cytotoxic/exhaustion/Tpex程序患者CI跨0，不赋予Tpex/终末身份。\n- 4914细胞及4914患者预设比较全量交付，独立复核4911/4368可计算项、标签/BH与46项输入哈希通过；官方5份源码git blob一致。75页图集及原始拟合日志、逐细胞表保存，冻结输入不改。\n- [实证报告](results/HUMAN_CD8_ADT_CAI_02_v1/HUMAN-CD8-ADT-CAI-02_evidence_report_v1.md)；[交付索引](results/HUMAN_CD8_ADT_CAI_02_v1/DELIVERY_INDEX.md)。状态EXECUTION COMPLETE / INDEPENDENT QC PASS / STOPPED，等待统筹阅读，不自动扩展分析。\n'''
current=root/'PROJECT_CURRENT.md';status=root/'STATUS.md'
shutil.copy2(current,run/'logs/PROJECT_CURRENT.pre_completion.md')
content=current.read_text(encoding='utf-8-sig');current.write_text(note+'\n'+content,encoding='utf-8')
with status.open('a',encoding='utf-8') as f:f.write('\n'+note)
files=[]
for p in sorted(run.rglob('*')):
 if p.is_file() and p.name!='DELIVERY_MANIFEST.json':
  with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
  files.append(dict(path=p.relative_to(run).as_posix(),bytes=p.stat().st_size,sha256=h))
(run/'DELIVERY_MANIFEST.json').write_text(json.dumps(dict(task=receipt['task'],files=files),ensure_ascii=False,indent=2),encoding='utf-8')
archive=base/'HUMAN_CD8_ADT_CAI_02_v1_delivery.zip'
with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
 for p in sorted(run.rglob('*')):
  if p.is_file():z.write(p,'HUMAN_CD8_ADT_CAI_02_v1/'+p.relative_to(run).as_posix())
with zipfile.ZipFile(archive) as z:assert z.testzip() is None
with archive.open('rb') as f:zh=hashlib.file_digest(f,'sha256').hexdigest()
(base/'HUMAN_CD8_ADT_CAI_02_v1_delivery_receipt.json').write_text(json.dumps(dict(archive=str(archive),sha256=zh,bytes=archive.stat().st_size,files=len(files)+1,report=str(run/receipt['report'])),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status='SEALED',files=len(files)+1,archive=str(archive),bytes=archive.stat().st_size,sha256=zh),ensure_ascii=False))
