"""Seal the failed single authorized resume02; do not resume or derive new analyses."""
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/resume02'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rec(p):return dict(relative_path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def save(name,o):
    with (RUN/name).open('x',encoding='utf-8') as f:json.dump(o,f,ensure_ascii=False,indent=2)
reads=[]
def read(p):
    reads.append(rec(p))
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
samples=read(RUN/'tables/sample_distribution.csv')
donors=read(RUN/'tables/donor_pool_distribution.csv')
historical=read(ROOT/'results/tables/atlas_CD8_B0_distribution01_donor_pool_coverage.csv')
old={(r['dataset'],r['record_key']):r for r in historical}
missing=[{k:r[k] for k in ['dataset','manifest_key','n_CD8','n_reference_label18']} for r in donors if (r['dataset'],r['manifest_key']) not in old]
overlap=[r for r in donors if (r['dataset'],r['manifest_key']) in old]
matches=all(int(r['n_CD8'])==int(old[(r['dataset'],r['manifest_key'])]['n_CD8']) for r in overlap)
summary=dict(sample_rows=len(samples),donor_pool_rows=len(donors),sample_total_CD8=sum(int(r['n_CD8']) for r in samples),sample_total_labels=sum(int(r['n_reference_label18']) for r in samples),donor_total_CD8=sum(int(r['n_CD8']) for r in donors),donor_total_labels=sum(int(r['n_reference_label18']) for r in donors),historical_rows=len(historical),historical_overlap=len(overlap),overlap_count_match=matches,historical_absent_keys=missing,missing_rows_all_zero_CD8=all(int(r['n_CD8'])==0 for r in missing))
assert summary['sample_total_CD8']==summary['donor_total_CD8']==16323
assert summary['sample_total_labels']==summary['donor_total_labels']==18
save('logs/return_partial_table_integrity.json',summary)
pre=json.loads((RUN/'logs/input_pre.json').read_text(encoding='utf-8'))
supp=json.loads((RUN/'logs/supplement_input_pre.json').read_text(encoding='utf-8'))
parent=json.loads((RUN/'logs/parent_failure_evidence_pre.json').read_text(encoding='utf-8'))
for group in [pre,supp,parent]:assert [rec(ROOT/r['relative_path']) for r in group]==group
save('logs/return_input_post.json',dict(original18=[rec(ROOT/r['relative_path']) for r in pre],technical_supplement8=[rec(ROOT/r['relative_path']) for r in supp],parent_evidence_unchanged=True,read_only_closeout_inputs=reads))
save('logs/return_actual_exit.json',dict(observed_utc=datetime.now(timezone.utc).isoformat(),preflight=dict(exit_code=0,tool_chunk='571a48'),resume02_analyze=dict(exit_code=1,tool_chunk='79259e',stdout='logs/analyze_stdout.log',stderr='logs/analyze_stderr.log'),v1=dict(exit_code=1,tool_chunk='14f6e9'),v2=dict(exit_code=1,tool_chunk='59a870'),analysis_restarted_after_failure=False))
header_issues=[]
for p in sorted((RUN/'tables').glob('*.csv')):
    with p.open(encoding='utf-8-sig',newline='') as f:fields=next(csv.reader(f))
    duplicates=[k for k,n in Counter(k.lower() for k in fields).items() if n>1]
    if duplicates:header_issues.append(dict(file=p.name,case_insensitive_collisions=duplicates,interpretation='Original n_cd8 plus derived n_CD8 retained; Python csv case-sensitive readable; PowerShell Import-Csv rejects; no source or output edited'))
save('logs/return_consumer_interface_limits.json',header_issues)
required=['reference18_provenance.csv','cell_source_overlay.csv','field_level_differences.csv','field_comparison_summary.csv','sample_distribution.csv','dataset_distribution.csv','donor_pool_distribution.csv','donor_condition_distribution.csv','condition_and_independent_unit_coverage.csv','concentration_and_coverage.csv','disease_comparison_feasibility.csv','minimal_metadata_gaps.csv','source_evidence_registry.csv','denominator_definitions.csv','qc_checks.csv']
save('return_required_artifact_manifest.json',[dict(relative_path='tables/'+n,status='PRESENT_PARTIAL_NOT_ACCEPTED' if (RUN/'tables'/n).exists() else 'NOT_EXECUTED') for n in required])
text='''# HUMAN-REFERENCE18-DISTRIBUTION-01 resume02 技术返回

PARTIAL / RETURN / AWAITING CONTROLLER REVIEW

## 已验证执行与停点

68项resume02接口预检exit0（571a48）。唯一授权实际analyze exit1（79259e），在v3第243行历史B0 donor计数交叉核查直接索引GSE131778/rca4时KeyError。已停止，未修补v3、未重试、未启动任何下游。

当前权威manifest明确保留零-CD8 donor，历史B0省略部分零行。交付者在sample历史核对中处理了零行缺失，却未将同一分母边界覆盖到donor核对和接口fixture；这是完整链预检缺口，不是新的生物学阴性。仅已有部分产物的只读完整性核对见logs/return_partial_table_integrity.json。

## 已生成与尚未完成

已有16323来源overlay、字段差异/两类technical NOT_USED审计、282别名审计、54样本分布、44个donor/pool/working行及donor×condition表。样本与donor层各自闭合16323/18；这些是未完整验收的部分执行结果。

尚未生成原任务要求的18来源专表、dataset summary、集中度、condition独立单位coverage、疾病可行性、最终科学QC和完整中文结果报告。不能以本技术返回报告替代上述必需交付，不能称EXECUTION COMPLETE。

另一个消费者接口限制：sample_distribution与donor_pool_distribution原n_cd8/新n_CD8大小写同名，Python csv区分大小写可读取，PowerShell Import-Csv拒绝。原字段未覆盖，值无损失；保留现状另列接口缺口，不在停点后修改表或脚本。

## 保全

18项原输入、8项新增技术输入、父run全部已锁失败证据hash一致。原v1/v2/本轮三次实际exit1均保留；68项预检PASS只证明已覆盖的接口，不证明全链无遗漏。技术Scrublet链NOT_USED；无补分数、删除细胞或阈值修改。0SSH/RDS/表达/ADT重复/疾病P值/Mouse/C1；STATUS及16323/11/127/473/18保持。

建议下一步指令：请统筹者验收此次RETURN及完整链预检遗漏；如需恢复，先明确历史零分母缺行与CSV消费者列名的统一处理范围。本执行者不自行再试。
'''
with (RUN/'return_evidence_report_zh.md').open('x',encoding='utf-8') as f:f.write(text)
save('return_status.json',dict(status='PARTIAL / RETURN / AWAITING CONTROLLER REVIEW',analysis_complete=False,analysis_restart=False,all_frozen_inputs_unchanged=True,SSH=0,RDS_reads=0))
files=sorted(p for p in RUN.rglob('*') if p.is_file())
save('return_output_manifest.json',dict(self_excluded=True,files=[dict(relative_path=p.relative_to(RUN).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in files],scripts=[rec(p) for p in sorted((ROOT/'scripts/atlas').glob('HUMAN_REFERENCE18_DISTRIBUTION_01_*.py'))],parent_failure_evidence_manifest=rec(RUN.parent/'return_output_manifest.json')))
print(json.dumps(dict(status='PARTIAL / RETURN',partial_integrity=summary,files=len(files),manifest_sha256=sha(RUN/'return_output_manifest.json')),ensure_ascii=False))
