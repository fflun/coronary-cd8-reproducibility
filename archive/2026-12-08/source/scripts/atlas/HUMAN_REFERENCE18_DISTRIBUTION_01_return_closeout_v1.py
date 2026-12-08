"""Preserve two stopped runs and close out a technical RETURN, without resuming analysis."""
import csv
import json
from collections import Counter
from pathlib import Path
from HUMAN_REFERENCE18_DISTRIBUTION_01_executor_v1 import ROOT,RUN,savej,table,record,digest,now,norm

def rows(name):
    with (RUN/'tables'/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

diff=rows('field_level_differences.csv')
count=Counter()
for r in diff:
    if r['difference_type']!='POPULATED_FIELD_CONFLICT':
        continue
    a,b=norm(r['prediction_value']),norm(r['reviewed_value'])
    category='BOTH_POPULATED_DIFFERENT' if a!='<MISSING>' and b!='<MISSING>' else 'ONE_SIDE_MISSING'
    count[(r['field'],category)]+=1
table('return_missingness_classification.csv',[dict(field=k[0],diagnostic_class=k[1],n=v,original_worker_classification_preserved='POPULATED_FIELD_CONFLICT',diagnostic_only=True) for k,v in sorted(count.items())])
pre=json.loads((RUN/'logs/input_pre.json').read_text(encoding='utf-8'))
post=[record(r['relative_path']) for r in pre]
assert pre==post
savej('logs/return_input_post.json',post)
rp=json.loads((RUN/'logs/resume01/input_pre.json').read_text(encoding='utf-8'))
rpost=[record(r['relative_path']) for r in rp]
assert rp==rpost
savej('logs/return_resume_input_post.json',rpost)
savej('logs/return_actual_exits.json',dict(observed_time=now(),v1=dict(pid=34448,exit_code=1,tool_chunk='14f6e9',stdout='logs/analyze_stdout.log',stderr='logs/analyze_stderr.log'),v2=dict(exit_code=1,tool_chunk='59a870',start='logs/resume01/analysis_start.json',stdout='logs/resume01_stdout.log',stderr='logs/resume01_stderr.log'),M0=dict(exit_code=0,tool_chunk='6b0f3c'),join_diagnostic=dict(exit_code=0,tool_chunk='2d4e17'),logs_separate=True))
table('return_requirement_implementation_evidence_gap.csv',[
dict(step='authority',requirement='Frozen local metadata task only',implementation='17 inputs plus authorization hash verified; no network/RDS',evidence='logs/M0_receipt.json;logs/return_input_post.json',gap='NONE',impact='Scientific inputs preserved',minimal_revision='NONE'),
dict(step='primary_key',requirement='Exact barcode then dataset+sample_id',implementation='v1 additionally asserted matching historical batch; v2 authorized alias fix',evidence='logs/join_diagnostic_v1.json;logs/resume01/fixture_receipt.json',gap='v1 overly strict assertion; authorized v2 fix passed fixtures',impact='v1 stopped before distributions; prior evidence preserved',minimal_revision='Already authorized and implemented; no redo'),
dict(step='field_semantics',requirement='Audit overlapping fields; preserve missing; stop hard nonempty scientific conflict',implementation='norm handles empty/NA equivalence but worker calls any other difference POPULATED_FIELD_CONFLICT',evidence='tables/field_comparison_summary.csv;tables/return_missingness_classification.csv',gap='One-side missing treated as two-side populated conflict; technical covariate missingness not differentiated',impact='v2 stopped before overlay/distribution output; not biological failure',minimal_revision='Controller decide explicit missingness classes and audit-only handling for unused technical fields; keep any genuine populated conflicts STOP'),
dict(step='analysis_and_delivery',requirement='Full denominators,18 provenance,feasibility,report',implementation='Source parsing and fixtures executed; metadata field audit written; downstream not reached',evidence='logs/resume01/reads.jsonl;logs/return_actual_exits.json',gap='Requested distribution/evidence outputs NOT EXECUTED',impact='Cannot report task complete or disease feasibility results',minimal_revision='Only after new Controller scoped decision; preserve existing files and no overwrite'),
dict(step='protection',requirement='No source/membership/STATUS change; no SSH/RDS/ADT/downstream',implementation='Read-only metadata and new isolated outputs',evidence='logs/return_input_post.json;logs/return_resume_input_post.json',gap='NONE',impact='18 frozen inputs plus four resume inputs unchanged',minimal_revision='Maintain all boundaries')])
report='''# HUMAN-REFERENCE18-DISTRIBUTION-01 技术返回证据包

PARTIAL / RETURN / AWAITING CONTROLLER DECISION

## 实际执行

M0真实exit0，17冻结输入与authorization hash通过，7个toy通过。v1真实exit1（14f6e9），因额外sample_batch文本断言停止。只读诊断确认16323 dataset+sample_id全部闭合，54骨架/49有细胞键，282旧batch差异仅GSE131778，所查临床字段冲突0。

按统筹key-interface resume v1另存executor_v2，保留v1；合法别名、跨样本拒绝两个fixture通过。v2真实exit1（59a870），停在重叠字段冲突断言。未完成来源overlay、分布或疾病可行性表；不得把本包写成原任务完成。

## 新停点及诊断

原worker把所有不等价差异标为POPULATED_FIELD_CONFLICT，但本次是ONE_SIDE_MISSING：scrublet_score 13171条、scrublet_high_gt_0_2 2993条。原审计原样保留，诊断分类另表；没有把缺失补值，没有重算Scrublet，也没有删除细胞。其他字段无该类差异。两侧皆非空且值不同数量见diagnostic表（本次为0），因此不能把执行器的分类文字直接解释为科学冲突或数据损坏。

按连续错误规则停止，不再修补/启动。要求—实现—证据—缺口—影响—最小修订已逐项列在return_requirement_implementation_evidence_gap.csv。需统筹决定：对本任务不参与任何数值分析的technical字段，是否保留原值、明确缺失类型并只审计；任何真正非空值/主键/临床硬冲突仍保持STOP。该建议不是恢复授权。

## 保全与未执行

18项原输入pre/post一致，4项恢复附录/新旧脚本/诊断脚本pre/post一致。v1、v2、原stdout/stderr、诊断、fixture与实际exit回执全部保留。未修改STATUS、16323/11/127/473/18及任何冻结文件；0SSH、0RDS、0表达、0蛋白值分析、0疾病检验、0Mouse/C1。资源没有长耗时任务继续运行。

本包manifest覆盖实际已生成制品及脚本，但不声称覆盖原任务所有必需科学交付。未执行项目在return_required_artifact_manifest.json明确标NOT_EXECUTED；不以缺失结果代表生物学阴性。

建议下一步指令：请统筹者验收技术返回，针对字段缺失分类与审计/阻断边界作最小裁决；未授权前不恢复。
'''
with (RUN/'return_evidence_report_zh.md').open('x',encoding='utf-8') as f:f.write(report)
savej('return_status.json',dict(time=now(),status='PARTIAL / RETURN / AWAITING CONTROLLER DECISION',task_complete=False,new_retry_started=False,SSH=0,RDS_reads=0,expression_reads=0,frozen_inputs_unchanged=True,downstream_started=False))
needed=['reference18_provenance.csv','cell_source_overlay.csv','sample_distribution.csv','dataset_distribution.csv','donor_pool_distribution.csv','donor_condition_distribution.csv','condition_and_independent_unit_coverage.csv','concentration_and_coverage.csv','disease_comparison_feasibility.csv','minimal_metadata_gaps.csv','source_evidence_registry.csv','denominator_definitions.csv','qc_checks.csv']
savej('return_required_artifact_manifest.json',[dict(relative_path='tables/'+n,status='PRESENT' if (RUN/'tables'/n).exists() else 'NOT_EXECUTED',reason='Stopped at technical-field missingness assertion before downstream output') for n in needed])
files=sorted(p for p in RUN.rglob('*') if p.is_file())
scripts=['executor_v1','executor_v2','join_diagnostic_v1','return_closeout_v1']
savej('return_output_manifest.json',dict(self_excluded=True,files=[dict(relative_path=p.relative_to(RUN).as_posix(),bytes=p.stat().st_size,sha256=digest(p)) for p in files],scripts=[record('scripts/atlas/HUMAN_REFERENCE18_DISTRIBUTION_01_'+s+'.py') for s in scripts],supplement_inputs=[record('reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_key_interface_resume_v1.md')]))
print(json.dumps(dict(status='PARTIAL / RETURN',files=len(files),missingness={str(k):v for k,v in count.items()},manifest_sha256=digest(RUN/'return_output_manifest.json')),ensure_ascii=False))
