from pathlib import Path
import json,shutil,sys,datetime,hashlib
from g314596_control import RUN,ROOT,sha,put
A=RUN/'analysis01'
def seal():
 assert json.loads((A/'verification_receipt.json').read_text())['status']=='PASS'
 assert not json.loads((A/'server_final_receipt.json').read_text())['remaining_task_processes']
 for name in ['g314596_control.py','g314596_analysis_prepare.py','g314596_analysis_transport.py','g314596_analysis_verify.py','g314596_analysis_report.py','g314596_analysis_seal.py']:
  shutil.copy2(Path(__file__).resolve().parent/name,A/'code'/name)
 put(A/'figures/visual_QA.json',dict(status='PASS',review='All three PNG figures opened and inspected. Fixed19 legend moved outside plotting area to remove overlap with APOBEC3G NA. No scientific calculations repeated.',figures=[dict(file=p.name,sha256=sha(p)) for p in sorted((A/'figures').glob('*.png'))]))
 admin=A/'administrative_before';admin.mkdir(exist_ok=True)
 for name in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:
  if not (admin/name).exists():shutil.copy2(ROOT/name,admin/name)
 oldchecks=[]
 for folder,name in [(RUN,'DELIVERY_MANIFEST.json'),(RUN/'recovery01','RECOVERY_MANIFEST.json')]:
  for v in json.loads((folder/name).read_text())['files']:
   ok=sha(folder/v['path'])==v['sha256'];assert ok;oldchecks.append(dict(path=str(folder/v['path']),sha256=v['sha256'],passed=ok))
 put(A/'prior_phase_integrity.json',dict(status='PASS',files=len(oldchecks),checks=oldchecks))
 index='''# GSE314596 已完成交付索引

主报告：[GSE314596_EVIDENCE_REPORT.md](GSE314596_EVIDENCE_REPORT.md)。21个DE及21个固定41程序GSEA全部完成；独立算术4,431项检查通过；等待统筹科学验收。

- [41程序完整主结果](tables/P16_all41_complete.csv)：包含7项NA、主17与全集双BH。
- [三队列41程序比较](tables/three_cohort_all41.csv)。
- [21分支程序全表](tables/all21_all41_complete.csv)、[分支汇总](tables/branch_summary.csv)、[留一摘要](tables/leave_one_all41_summary.csv)。
- [固定19全表](tables/P16_fixed19_complete.csv)、[固定853全表](tables/P16_fixed853_complete.csv)、[21分支19全表](tables/all21_fixed19_complete.csv)。
- [独立核验](verification_receipt.json)、[核验逐项](tables/independent_checks.csv)、[原对象保全及远端新RDS清单](server_final_receipt.json)。
- figures/：三张图，各PNG/PDF，及视觉核验记录。
- remote/de/：21分支模型参数、设计、文库QC、853基因结果及患者logCPM差。
- remote/programs/：21分支41程序、完整rank、leading edge及成员覆盖。
- remote/pseudobulk/：主分析全基因整数计数CSV.gz、全部分支文库设计及16基因独立核验计数；完整新RDS保存在server_final_receipt指向的服务器位置。
- code/、inputs/、design_freeze.json：实际驱动、冻结来源函数、适配/验证/汇总代码与输入。原函数没有修改，只有入口适配。不要在现有完整目录重新启动；新运行须使用独立目录并保留其授权。
- execution.jsonl、ssh*/、remote/logs/、remote/environment_*/：连接、进程、实际R版本及合成预检。
- administrative_before/：行政文件交付前快照，不是科学输入。

analysis01是新阶段；父目录PROGRESS_REPORT及recovery01的PENDING文字保留历史，当前执行状态以本目录completion及验证回执为准。没有新增临床组间、PAGA/DPT、蛋白或TCR分析。
'''
 (A/'DELIVERY_INDEX.md').write_text(index,encoding='utf-8')
 manifest=[dict(path=p.relative_to(A).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(A.rglob('*')) if p.is_file() and p.name not in ['DELIVERY_MANIFEST.json','PROJECT_COPY_RECEIPT.json']]
 put(A/'DELIVERY_MANIFEST.json',dict(task='HUMAN-GSE314596-FROZEN-AB-PROGRAM-01',status='EXECUTION_COMPLETE_QC_PASS_AWAITING_REVIEW',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=manifest))
 print('SEALED',len(manifest),'files',sum(v['bytes'] for v in manifest),'bytes')
def publish():
 dest=ROOT/'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01';assert not dest.exists(),'No overwrite: inspect existing delivery'
 manifest=json.loads((A/'DELIVERY_MANIFEST.json').read_text())
 for v in manifest['files']:assert sha(A/v['path'])==v['sha256']
 # Keep old phase manifests and contents unchanged; only append a new phase directory.
 shutil.copytree(A,dest)
 for v in manifest['files']:assert sha(dest/v['path'])==v['sha256']
 link=ROOT/'reports/HUMAN-GSE314596-FROZEN-AB-PROGRAM-01_executor_evidence_v1.md';assert not link.exists()
 link.write_text('''# GSE314596 冻结A/B与固定41程序：已执行交付

2026-10-17。21个患者配对edgeR和21套GSEA完成，独立核验4,431项通过，原对象及冻结输入保留。主分析16患者903候选/399参照；17个预定核心程序15可评且同向、12项主BH支持；固定19基因14可评、8项固定853-BH支持。U-only及深度敏感性限制完整报告。

[完整实证报告](../results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/GSE314596_EVIDENCE_REPORT.md)

[交付索引](../results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/DELIVERY_INDEX.md)

状态EXECUTION COMPLETE / INDEPENDENT ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW。仅批准背景适配，不据此认定跨队列细胞身份严格等价或Tpex功能。未新增临床比较、轨迹或TCR分析。
''',encoding='utf-8')
 scripts=ROOT/'scripts/atlas/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_analysis01';assert not scripts.exists();shutil.copytree(A/'code',scripts)
 receipt=dict(status='PROJECT_COPY_VERIFIED',workspace=str(A),project=str(dest),files=len(manifest['files']),all_hashes_match=True,report=str(link),scripts=str(scripts))
 put(A/'PROJECT_COPY_RECEIPT.json',receipt);put(dest/'PROJECT_COPY_RECEIPT.json',receipt)
 # Append a completed-stage entry, never replacing historical STATUS content.
 status=ROOT/'STATUS.md';before=status.read_bytes();addition='\n\n## 2026-10-17 HUMAN-GSE314596-FROZEN-AB-PROGRAM-01 completed\n\n已按用户批准的冻结cluster 6完成21个配对edgeR及21套固定41程序GSEA。P16为16患者903/399；主17程序15可评全部同向、12主BH支持，U11_depth降为6，限制保留；固定19中14可评8项固定853-BH通过。独立算术4,431项PASS，3保护对象前后SHA一致，无任务进程。新交付：results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/DELIVERY_INDEX.md。等待统筹验收，不自动扩展分析。\n'
 assert b'HUMAN-GSE314596-FROZEN-AB-PROGRAM-01 completed' not in before
 with status.open('ab') as h:h.write(addition.encode('utf-8'))
 put(A/'ADMINISTRATIVE_APPEND_RECEIPT.json',dict(file=str(status),before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=sha(status),old_bytes_preserved=status.read_bytes().startswith(before),PROJECT_CURRENT_modified=False))
 print(json.dumps(receipt,ensure_ascii=False,indent=2))
if __name__=='__main__':globals()[sys.argv[1]]()
