"""Evidence-only closeout at the frozen dependency transport stop condition."""
from pathlib import Path
import json,hashlib,datetime,csv
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';D=RUN/'env_ir1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(n,x):
 with (D/n).open('x',encoding='utf-8') as f:json.dump(x,f,indent=2,ensure_ascii=False)
freeze=json.loads((ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_input_freeze_v1.json').read_text(encoding='utf-8'))
rows=[]
for x in freeze['inputs']+[freeze['taskbook']]:
 p=Path(x['path']);h=sha(p);rows.append(dict(path=str(p),expected_sha256=x['sha256'],sha256=h,bytes=p.stat().st_size,unchanged=h==x['sha256'] and p.stat().st_size==x['bytes']))
add=ROOT/'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR1_executor_addendum_v1.md'
assert sha(add)=='0e16d8b468295f84b1ed26e09dbf8577c71c6eb895941534ebd817683f4ff7eb'
save('preflight/input_post.json',{'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'inputs':rows,'all_unchanged':all(x['unchanged'] for x in rows),'addendum_sha256':sha(add),'controller_freeze_sha256':sha(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR1_controller_freeze_v1.json')})
m=json.loads((D/'sources/download_manifest.json').read_text());assert m['status']=='ENVIRONMENT INPUT UNRESOLVED'
with (D/'preflight/package_transport_summary.csv').open('x',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['package','version','status','attempts','sha256']);w.writeheader()
 for x in m['rows']:w.writerow({k:x.get(k,'') for k in ['package','version','status','sha256']}|{'attempts':len(x['attempts'])})
text='''# HUMAN-CD8-REFERENCE-MAP-01-ENV-IR1 执行证据

## Execution status

PARTIAL / ENVIRONMENT BLOCKED / SCIENCE NOT STARTED

仅完成限定的同版本源码取件和本地核验；按冻结停止条件终止。未开始本轮SSH、安装、恢复worker、toy、RDS读取或mapping。

## 实际结果与失败

- colorspace 2.1-3、R.utils 2.13.0、SingleCellExperiment 1.32.0：复用已有文件，压缩/DESCRIPTION/官方PACKAGES MD5与本地SHA校验通过。
- SummarizedExperiment 1.40.0：本轮取得并通过同样核验。
- SparseArray 1.10.10：原URL远端关闭连接；TUNA官方镜像404。
- DelayedArray 0.36.1、Biobase 2.70.0：原URL SSL unexpected EOF；同一官方镜像404。
- 三个失败包均用完本轮每包两次机会；两worker，总墙钟约9.55秒，未增加第三来源或重试。404只证明本次指定URL失败，不证明该包全球不存在。

镜像资格来自 https://bioconductor.org/about/mirrors/ ，实际URL/错误/HTTP头/最终重定向/每次退出保存在sources/download_manifest.json及logs/逐包记录。有效制品和partial均保留，不把partial当成功。

## 要求—实现—证据—缺口—影响—最小修订

原任务要求固定算法真实映射；权威输入/名称锁未变。旧worker在environment真实exit1，本轮只能按冻结版本闭合依赖再离线安装。现在取件阶段缺3个包，依赖DAG尚未闭合，所以不能启动安装/科学步骤。实现未放宽科学方法，也没有生物学阴性结果。需统筹者裁决是否另行允许具体同制品运输恢复；本轮不自行扩源或延长预算。

## Inputs / Outputs / QC

原160冻结输入及taskbook的逐项现时hash对照见preflight/input_post.json；附录hash亦核验。运行前已核原真实退出及未进入读取，旧日志完整保留。本轮只读取源码包/工程文件，不读取表达对象。科学参数/16323/11/127/473、原RDS、STATUS均未写入。

本轮文件、大小和hash见output_manifest.json；源码脚本记录于script_manifest.json。正式mapping/table/figure均NOT_EXECUTED，不能把下载校验计作科学QC通过。

## Needs controller decision

是否授权针对三个缺包的新的明确运输路径；本次附录的停止条件已满足，执行者停止。

建议下一步指令：验收ENV-IR1技术阻断证据，再裁决是否授权同版本依赖制品的最小运输修订。
'''
(D/'executor_evidence_report.md').write_text(text,encoding='utf-8')
save('script_manifest.json',[{'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size} for p in [ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir1_fetch.py',Path(__file__)]])
save('final_phase_status.json',{'status':'PARTIAL / ENVIRONMENT BLOCKED / SCIENCE NOT STARTED','stop_condition':'three required packages exhausted two attempts each','environment_install_started':False,'ssh_attempts':0,'query_RDS_reads':0,'reference_RDS_reads':0,'mapping_started':False,'frozen_inputs_unchanged':all(x['unchanged'] for x in rows),'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
files=[{'path':str(p.relative_to(D)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(D.rglob('*')) if p.is_file()]
save('output_manifest.json',{'scope':'ENV-IR1 local engineering evidence only','self_hash_external':True,'files':files})
print(json.dumps({'files':len(files),'input_checks':len(rows),'unchanged':all(x['unchanged'] for x in rows),'manifest_sha256':sha(D/'output_manifest.json')}))
