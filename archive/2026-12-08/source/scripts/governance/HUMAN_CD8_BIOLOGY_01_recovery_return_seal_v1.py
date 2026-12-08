"""Additive failure sealing only; no transport or archive extraction."""
import json,hashlib,csv,tarfile
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
OLD=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run01'
NEW=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def rec(p):return dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p))
def save(p,obj):
    with p.open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def main():
    assert not NEW.exists()
    prior=[]
    with (OLD/'tables/output_manifest.csv').open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            p=ROOT/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'];prior.append(rec(p))
    for name in ['tables/output_manifest.csv','logs/seal.json']:prior.append(rec(OLD/name))
    snapshots=json.loads((OLD/'transport/local_pre.json').read_text(encoding='utf-8'))
    for r in snapshots:
        for p in [ROOT/r['path'],OLD/'inputs'/r['path']]:assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'];prior.append(rec(p))
    with tarfile.open(OLD/'transport/input_bundle.tar') as t:
        expected={'inputs/'+r['path'] for r in snapshots}|{'local_pre.json'};actual={m.name for m in t.getmembers() if m.isfile()}
    difference=dict(expected_only=sorted(expected-actual),actual_only=sorted(actual-expected),diagnosis='Implementation compared Windows manifest path literally with POSIX tar member; not evidence of archive corruption',correction_executed=False)
    NEW.mkdir();r=NEW/'recovery';r.mkdir()
    save(r/'path_representation_conflict.json',difference)
    save(r/'run01_and_inputs_preservation.json',dict(records=prior,original_outputs=59,snapshots=49,all_match=True))
    status='RETURN / TRANSPORT INTERRUPTED OR INTEGRITY CONFLICT'
    qc=dict(status=status,reason='LOCAL_IMPLEMENTATION_PATH_REPRESENTATION_CONFLICT',scientific_steps='NOT_EXECUTED',expression_read=False,remote_preflight_calls=0,remote_mutating_calls=0,extraction_performed=False,run02_created_only_for_failure_evidence=True)
    save(r/'recovery_QC.json',qc)
    with (r/'error.log').open('x',encoding='utf-8') as f:f.write('Tool-output-derived failure record, not original captured stream.\nHUMAN_CD8_BIOLOGY_01_staging_recovery_v1.py:138 -> archive_validate:43 -> check:22\nRuntimeError: file member closure\nFailure occurred before local run02 creation or any SSH invocation.\n')
    script=ROOT/'scripts/governance/HUMAN_CD8_BIOLOGY_01_staging_recovery_v1.py'
    controls=[script,Path(__file__).resolve(),ROOT/'reports/tasks/HUMAN-CD8-BIOLOGY-01-STAGING-RECOVERY-01_executor_task_v1.md',ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01-STAGING-RECOVERY-01_task_freeze_v1.json']
    save(r/'control_manifest.json',[rec(p) for p in controls])
    report=ROOT/'reports/HUMAN-CD8-BIOLOGY-01_STAGING-RECOVERY-01_executor_evidence_v1.md'
    with report.open('x',encoding='utf-8') as f:
        f.write('''# HUMAN-CD8-BIOLOGY-01-STAGING-RECOVERY-01 — EXECUTOR RETURN

RETURN / TRANSPORT INTERRUPTED OR INTEGRITY CONFLICT

Execution status: FAILED（本地恢复helper路径表示实现错误，非传输失败或已证明的归档内容冲突）。

## 实际执行与停止点

核验恢复taskbook/freeze、原科学控制、run01的59产物及49输入/副本，读取本地同hash tar审核成员。没有调用SSH预检或远端解包：两者调用次数均为0；没有重传归档、readRDS、科学M0或任何分析。

本地审核误报file member closure。唯一差异是local_pre.json里`results\\tables\\HUMAN-CD8-BIOLOGY-01_task_freeze_v1.json`与tar内`inputs/results/tables/HUMAN-CD8-BIOLOGY-01_task_freeze_v1.json`的分隔符表示；helper把前者直接拼接inputs/，没有将源Windows相对路径映射为归档POSIX路径。不得把此错误误称为tar路径穿越、extra file或输入损坏。

错误来自本执行者实现。没有修改原清单、归档或科学规则，也没有修复脚本后重跑。失败脚本原样保留。运行未能写出原始stderr文件，因为失败发生在创建恢复日志目录之前；error.log明确为工具输出转录，不能冒充原始stream。

## 保全与产物

封存再次核验run01的59项产物、manifest/seal、49源文件及旧副本全部一致。原科学任务书、STATUS、127/473和B1匹配不变。远端本轮未接触，不能声称本轮live RDS/远端门禁已通过；既有远端状态仅来自前次记录。

本地run02此前不存在，仅在错误后排他创建run02/recovery以保留本次失败证据；没有inputs/local_pre或科学tables/figures/logs。远端run02未由本脚本创建。

证据：`results/HUMAN_CD8_BIOLOGY_01_v1/run02/recovery/`中的path_representation_conflict.json、run01_and_inputs_preservation.json、recovery_QC.json、control_manifest.json、error.log、active/sealed.log、output_manifest.json和seal.json。脚本为scripts/governance/HUMAN_CD8_BIOLOGY_01_staging_recovery_v1.py（失败版本）及仅封存的recovery_return_seal_v1.py。所有精确路径/尺寸/hash见manifest。

## 需统筹者裁决

恢复未完成，不能发布RECOVERY PASS。建议仅裁决源清单相对路径到tar成员的安全规范化，以及保留本地run02/recovery失败记录前提下的后续执行路径；不得放宽tar成员对反斜线、绝对路径、重复、链接等安全拒绝规则。此建议不是修复或重启授权。

建议下一步指令：请Controller验收本地路径表示错误证据，决定是否授权最小实现修复及保留失败记录的恢复路径；正式科学分析继续暂停。
''')
    for name in ['active.log','sealed.log']:
        with (r/name).open('x',encoding='utf-8') as f:f.write(datetime.now(timezone.utc).isoformat()+' '+status+'; no SSH calls, no extraction, no science\n')
    for item in prior:assert rec(Path(item['path']))==item
    out=[rec(p) for p in sorted(r.rglob('*')) if p.is_file()]+[rec(report)]+[rec(p) for p in controls]
    save(r/'output_manifest.json',out)
    save(r/'seal.json',dict(**qc,output_records=len(out),manifest_sha256=sha(r/'output_manifest.json')))
    print(json.dumps(dict(status=status,outputs=len(out),manifest_sha256=sha(r/'output_manifest.json'))))
if __name__=='__main__':main()
