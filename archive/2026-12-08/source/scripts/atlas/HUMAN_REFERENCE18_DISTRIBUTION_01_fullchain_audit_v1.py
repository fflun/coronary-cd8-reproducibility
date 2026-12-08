"""Controller-requested read-only interface audit; not a third analysis attempt."""
import ast
import csv
import json
from collections import Counter
from HUMAN_REFERENCE18_DISTRIBUTION_01_executor_v1 import ROOT,RUN,PRED,PREFIX,record,digest,norm,now

OUT=RUN/'fullchain_audit01'
OUT.mkdir()
reads=[]
def readcsv(rel):
    reads.append(record(rel))
    with (ROOT/rel).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def tab(name,rs):
    with (OUT/name).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def sj(name,o):
    with (OUT/name).open('x',encoding='utf-8') as f:json.dump(o,f,ensure_ascii=False,indent=2)

pred=readcsv(PRED)
meta=readcsv(PREFIX+'cell_metadata.csv')
mi={r['barcode']:r for r in meta}
assert len(mi)==len(pred)==16323
summary=[]
assoc=Counter()
for field in sorted(set(pred[0])&set(meta[0])):
    cc=Counter()
    for p in pred:
        m=mi[p['barcode']]
        a,b=p[field],m[field]
        cat='EXACT' if a==b else ('REPRESENTATION_EQUIVALENT' if norm(a)==norm(b) else ('ONE_SIDE_MISSING' if '<MISSING>' in (norm(a),norm(b)) else 'BOTH_POPULATED_DIFFERENT'))
        cc[cat]+=1
        if field.startswith('scrublet'):
            assoc[(field,p['dataset'],cat,p['scrublet_score_available'],m['scrublet_score_available'],a if field!='scrublet_score' else ('MISSING' if norm(a)=='<MISSING>' else 'PRESENT'),b if field!='scrublet_score' else ('MISSING' if norm(b)=='<MISSING>' else 'PRESENT'))]+=1
    summary.append(dict(field=field,n=16323,exact=cc['EXACT'],representation_equivalent=cc['REPRESENTATION_EQUIVALENT'],one_side_missing=cc['ONE_SIDE_MISSING'],both_populated_different=cc['BOTH_POPULATED_DIFFERENT'],blocking_policy='CONTROLLER_DECISION_PENDING; no broad ignore'))
tab('shared_field_classification.csv',summary)
tab('scrublet_missingness_availability.csv',[dict(field=k[0],dataset=k[1],difference_class=k[2],pred_available=k[3],reviewed_available=k[4],pred_value_or_presence=k[5],reviewed_value_or_presence=k[6],n=n) for k,n in sorted(assoc.items())])
script='scripts/atlas/HUMAN_REFERENCE18_DISTRIBUTION_01_executor_v2.py'
reads.append(record(script))
source=(ROOT/script).read_text(encoding='utf-8')
tree=ast.parse(source)
fn=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='counts')
keys=sorted({n.slice.value for n in ast.walk(fn) if isinstance(n,ast.Subscript) and isinstance(n.slice,ast.Constant) and isinstance(n.slice.value,str)})
assert keys==['author_label','legacy_membership']
tab('downstream_dependency_audit.csv',[
dict(component='counts',source_lines='94-102',technical_values_used_for_calculation=False,technical_passthrough=False,evidence='AST string subscript keys: '+','.join(keys),impact='No Scrublet selection/numerator/denominator dependency'),
dict(component='sample_distribution',source_lines='261-270',technical_values_used_for_calculation=False,technical_passthrough=True,evidence='counts(by_sample[key]); **s copies frozen sample manifest including n_scrublet_high_gt_0_2',impact='Not fully absent from output: inherited technical metadata column, no recalculation or threshold use'),
dict(component='cell_source_overlay',source_lines='237-247',technical_values_used_for_calculation=False,technical_passthrough=True,evidence='prediction_ and reviewed_ copies include original Scrublet fields',impact='Keep both source/missingness semantics; must not claim technical values mutually validated'),
dict(component='reference18_provenance',source_lines='313-320',technical_values_used_for_calculation=False,technical_passthrough=False,evidence='Explicit selected clinical/sample fields plus label/confidence/cluster/membership and count summaries',impact='No Scrublet filter or derived effect'),
dict(component='donor_condition_dataset_concentration',source_lines='273-312',technical_values_used_for_calculation=False,technical_passthrough=False,evidence='counts(groups) plus sample/donor condition keys; no Scrublet selection',impact='No effect computation dependency'),
dict(component='feasibility_eligibility',source_lines='321-327;348',technical_values_used_for_calculation=False,technical_passthrough=False,evidence='Frozen clinical criteria and unit coverage; analysis_type eligible authorization checks',impact='No technical threshold or P value'),
dict(component='global_field_gate',source_lines='234-235;248-253',technical_values_used_for_calculation=False,technical_passthrough=False,evidence='Any norm difference classified POPULATED_FIELD_CONFLICT then globally asserted empty',impact='Overbroad stopping dependency; missingness audit versus blocking rule needs explicit revision')])
writers=[]
for n in ast.walk(tree):
    if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id in ['savej','table'] and n.args and isinstance(n.args[0],ast.Constant):
        name=n.args[0].value
        if isinstance(name,str):
            rel=('tables/' if n.func.id=='table' else '')+name
            writers.append(dict(line=n.lineno,writer=n.func.id,target=rel,exists_now=(RUN/rel).exists(),mode='exclusive x',future_requirement='Existing audit/history targets must not be overwritten; use approved new version path or hash-verified reuse'))
tab('writer_path_inventory.csv',sorted(writers,key=lambda r:r['line']))
tab('resume_fullchain_preflight_plan.csv',[
dict(stage='inputs',required_change='No scientific changes; preserve v1/v2/return package; lock new appendix/script separately',future_test='All original18 and resume4 hashes unchanged; exact cell/sample/role closures',authorization='NOT_STARTED_PENDING_CONTROLLER'),
dict(stage='field classifier',required_change='Explicit EXACT/representation/missingness/two-populated categories; only approved technical missingness nonblocking',future_test='Both observed missingness patterns; genuine clinical/key/value mismatch must STOP; no generic ignore',authorization='NOT_STARTED_PENDING_CONTROLLER'),
dict(stage='output routing',required_change='Separate approved resume02 log directory; preserve existing two field audit outputs; approve versioned replacement audit filenames and source/report references',future_test='Enumerate all writes before run, reject collision outside explicit hash-verified reuse; no resume01 mkdir collision',authorization='NOT_STARTED_PENDING_CONTROLLER'),
dict(stage='full synthetic chain',required_change='No real data; synthetic small metadata covers all writer/table/report/manifest paths',future_test='zero-CD8 and repeated donor/pool/alias fixtures, stale hash, duplicate key, genuine conflict; actual worker exit then closeout; second invocation fails safely',authorization='NOT_STARTED_PENDING_CONTROLLER'),
dict(stage='required/manifest closeout',required_change='Validate required artifacts before final completion status; include all failure and return artifacts and every script including closeout/audit',future_test='Unique relative paths, bytes/hash exact, self-exclusion; no completion before required check or real exit; report technical NOT_USED restrictions honestly',authorization='NOT_STARTED_PENDING_CONTROLLER'),
dict(stage='scientific counts',required_change='Counts/provenance/eligibility unchanged; no Scrublet repair or testing',future_test='Independent aggregation checks only after explicit resume authorization; no identity/Disease/Mouse expansion',authorization='NOT_STARTED_PENDING_CONTROLLER')])
pre=json.loads((RUN/'logs/input_pre.json').read_text(encoding='utf-8'))
rp=json.loads((RUN/'logs/resume01/input_pre.json').read_text(encoding='utf-8'))
assert [record(r['relative_path']) for r in pre]==pre
assert [record(r['relative_path']) for r in rp]==rp
sj('inputs_pre_post.json',dict(reads_pre=reads,reads_post=[record(r['relative_path']) for r in reads],original18_unchanged=True,resume4_unchanged=True))
report='''# 只读完整接口链复核（未恢复分析）

两侧非空且不同的共用字段记录为0。scrublet_score的13171条是pred有数值、reviewed空；availability在该dataset保持有值可用标志，但不能据此补回reviewed score。scrublet_high_gt_0_2的2993条为pred NA、reviewed FALSE；availability为不可用，不能把FALSE解释为实测低doublet风险。原冻结表和值全部保持。

counts函数的实际AST索引仅author_label和legacy_membership；sample/donor/condition是精确分组键。provenance、集中度和可行性没有Scrublet数值筛选或计算依赖。然而overlay透传所有原字段、sample表透传冻结n_scrublet_high_gt_0_2列，因此不应声称下游完全不包含technical信息。需要明确NOT_USED_FOR_DISTRIBUTION及原值未共同验证，而非修分数/补空或忽略所有冲突。

整个执行链的第二个实现缺口是将缺失差异标成非空冲突并阻断所有输出。附加发现：直接重跑v2会撞已有resume01目录以及两个field表；这些是exclusive-x保护，不能删除绕过。finalize当前先写completion再核required，未来应改为先核required与实际exit、再写完成标志；manifest脚本列表需要补入return/audit/closeout。上述为代码审阅结论，尚未实施修复。

writer inventory逐项列出实际目标/是否存在；preflight plan覆盖从输入、分类、路径、完整synthetic链到实际exit与manifest。没有运行第三次analysis或toy，没有数值分布结果可验收。

建议下一步指令：请统筹明确批准technical链NOT_USED及一次性完整接口修订/合成预检范围；保留现有包，未授权前停止。
'''
with (OUT/'fullchain_review_zh.md').open('x',encoding='utf-8') as f:f.write(report)
sj('status.json',dict(time=now(),status='READ_ONLY_FULLCHAIN_REVIEW_COMPLETE / AWAITING_CONTROLLER',analysis_restarted=False,script_modified=False,SSH=0,RDS_reads=0,expression_reads=0,shared_fields=len(summary),both_populated_differences=sum(r['both_populated_different'] for r in summary)))
files=sorted(p for p in OUT.iterdir() if p.is_file())
sj('manifest.json',dict(files=[dict(relative_path=p.name,bytes=p.stat().st_size,sha256=digest(p)) for p in files],scripts=[record(__file__)],input_scripts=[record(script)]))
print(json.dumps(dict(status='READ_ONLY_AUDIT_COMPLETE',shared_fields=len(summary),both_populated_differences=sum(r['both_populated_different'] for r in summary),manifest_sha256=digest(OUT/'manifest.json')),ensure_ascii=False))
