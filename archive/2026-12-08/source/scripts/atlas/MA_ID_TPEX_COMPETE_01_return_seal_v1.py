"""Seal failed run01 without importing, repairing, or rerunning its analysis."""
import csv
import hashlib
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/MA_ID_TPEX_COMPETE_01_v1/run01'
REPORT = ROOT / 'reports/MA-ID-TPEX-COMPETE-01_executor_evidence_v1.md'
SCRIPT = ROOT / 'scripts/atlas/MA_ID_TPEX_COMPETE_01_v1.py'

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()

def write_csv(path, rows):
    with path.open('x', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def record(path):
    return dict(path=str(path.relative_to(ROOT)), bytes=path.stat().st_size, sha256=sha(path))

def main():
    # Refuse sealing over an earlier seal; preserve failed artifacts byte-for-byte.
    seal = RUN / 'logs/return_seal.json'
    assert not seal.exists() and not REPORT.exists(), 'Existing handoff: do not overwrite'
    originals = [RUN/'logs/active.log', RUN/'logs/error.log', RUN/'tables/input_pre.csv', SCRIPT]
    retained = [record(p) for p in originals]
    error = (RUN/'logs/error.log').read_text(encoding='utf-8')
    assert "UnboundLocalError: cannot access local variable 'role'" in error
    with (RUN/'tables/input_pre.csv').open(encoding='utf-8-sig', newline='') as f:
        pre = list(csv.DictReader(f))
    assert len(pre) == 35
    post = []
    for r in pre:
        p = Path(r['path'])
        n, h = p.stat().st_size, sha(p)
        post.append(dict(path=str(p), role=r['role'], bytes_pre=r['bytes'], bytes_post=n,
                         sha256_pre=r['sha256'], sha256_post=h,
                         unchanged=n == int(r['bytes']) and h == r['sha256']))
    write_csv(RUN/'tables/input_pre_post.csv', post)
    unchanged = all(r['unchanged'] for r in post)
    qc = [
        dict(check='32 manifest inputs plus freeze, manifest, STATUS pre/post', status='PASS' if unchanged else 'FAIL', evidence=f'{sum(r["unchanged"] for r in post)}/35 unchanged'),
        dict(check='Analysis execution', status='FAIL', evidence='UnboundLocalError in main at role(r), before role/partition prelock and contrast generation'),
        dict(check='Previously executed key/count assertions', status='REACHED_WITHOUT_ASSERTION_FAILURE', evidence='Script lines before error: 1757 keys,8 clusters,29 units,70 flags,315/15/13 nested,95 HOLD,305 entry-clear,114 unmeasured,607 ADT keys; no completed per-cell role audit'),
        dict(check='Full M0 role and partition audit', status='NOT_COMPLETED', evidence='Failed at first role evaluation; do not infer full QC pass'),
        dict(check='M1/M2/M3 scientific outputs', status='NOT_EXECUTED', evidence='No unit contrasts, dependency ledger, consistency, multimodal linkage or explanation evidence generated'),
        dict(check='Frozen RDS/human expression', status='NOT_READ_NOT_MODIFIED', evidence='Only scoped table/control inputs accessed by failed script; no RDS or human inputs loaded'),
        dict(check='Repair/retry', status='NOT_EXECUTED', evidence='Original failed script and run01 preserved; no role rename or main rerun'),
    ]
    write_csv(RUN/'tables/return_QC.csv', qc)
    stages = ['membership_partition_closure','reference_roles_overlap_and_availability','definition_dependency_ledger',
              'unit_competing_state_contrasts','source_cluster_consistency','lineage_vs_state_overlay',
              'existing_multimodal_linkage','competing_explanation_evidence']
    write_csv(RUN/'tables/output_completion_status.csv', [dict(deliverable=s,status='NOT_GENERATED',reason='Implementation stop before role prelock; NOT a biological null') for s in stages])
    now = datetime.now(timezone.utc).isoformat()
    text = f'''# MA-ID-TPEX-COMPETE-01 EXECUTOR RETURN EVIDENCE PACKAGE

## Task / Execution status

MA-ID-TPEX-COMPETE-01 — Frozen-state Within-unit Competing-explanation Contrast

**RETURN / INPUT OR IMPLEMENTATION CONFLICT**

Execution status: FAILED（实现错误；分析未完成）。本包仅封存失败证据，不是完整科学结果包。

## What was done / Inputs

用户明确授权后，本地单 worker、内部单线程启动 run01 一次。核对32项冻结 manifest 输入及任务书；输入清单、冻结记录及 STATUS 另作快照，共35项。

任务书 SHA-256：`3cdea05c7eb032766b93f572161f2dc770c581d2286f1c23416ea3b67f06fbc1`。
精确输入路径、尺寸、运行前后 hash 见 `tables/input_pre_post.csv`。

## Key results / QC

封存时输入及控制快照保持一致：**{sum(r['unchanged'] for r in post)}/35**。STATUS 未修改。
执行到异常前，脚本已通过1757四表唯一键、8 clusters、29 units、70 flags、315/15/13嵌套、95 HOLD、305 entry-clear、114 γδ未测及607 ADT键数量断言。上述来自已执行控制流，并不表示全部逐细胞角色、source/overlay或比较QC完成。

尚未生成任何同单位竞争差异、定义依赖结论或新科学证据；未执行八基因数值提取、program汇总差异、ADT/TCR重算。不能把 NOT_EXECUTED 写成 NA生物学结果或无差异。

## Problems found

执行者编写的脚本发生 `UnboundLocalError`：`main()` 内后续 `for role, rs in ...` 将 `role` 判为局部变量，导致较早的 `vr=role(r)` 无法调用同名函数。异常发生在原脚本第62行；完整 traceback 原样保留于 `logs/error.log`。这是执行者实现错误，不是输入缺失、冻结冲突或生物学阴性。

按任务书§7停止，不修复后自动重跑。失败脚本、active.log、error.log 和 input_pre.csv 均原样保留。封存仅生成只读完整性复核和交接文件，不导入或执行原分析脚本。

## Outputs

根目录：`{RUN}`。

- `tables/input_pre.csv`：失败前输入快照。
- `tables/input_pre_post.csv`：35项运行前后完整性对照。
- `tables/return_QC.csv`：明确区分已执行检查、失败及未完成项目。
- `tables/output_completion_status.csv`：必需科学产物未生成清单。
- `logs/active.log`、`logs/error.log`：原始运行与错误记录。
- `logs/sealed.log`、`logs/return_seal.json`：追加封存记录及原失败文件保全 hash。
- `tables/output_manifest.csv`：本证据包、报告和两份脚本的尺寸/hash清单；seal另记录manifest hash，避免自引用。
- 原失败脚本：`{SCRIPT}`。
- 仅封存脚本：`{Path(__file__).resolve()}`。
- 本报告：`{REPORT}`。

## Changes from plan / Needs orchestrator decision

唯一偏离：实现错误使本轮早停，正式比较未执行。未改变冻结315/15/13、1757、95 overlay、human127/473、阈值、数据来源或身份命名；未修改任何 frozen RDS，未启动下游。

需统筹者裁决：是否授权针对名称遮蔽的实现修复及保留run01前提下的重新执行路径。该建议不构成修复或重启授权。未完成部分仍须完整执行和验收，不能因修复此一错误即认为其余代码已验证。

TARGET_IDENTITY=NOT_ESTABLISHED；TPEX_READY=FALSE。

## Recommended next action

建议下一步指令：请统筹者验收本RETURN证据包，裁决是否授权局部实现修复及独立重启路径；冻结科学规则保持不变。

封存时间（UTC）：{now}；Python {platform.python_version()}。
'''
    with REPORT.open('x',encoding='utf-8') as f:
        f.write(text)
    with (RUN/'logs/sealed.log').open('x',encoding='utf-8') as f:
        f.write(f'{now} RETURN / INPUT OR IMPLEMENTATION CONFLICT; no retry; 35 snapshots unchanged={unchanged}; original artifacts preserved; no scientific conclusions.\n')
    assert retained == [record(p) for p in originals], 'Failure artifacts changed during sealing'
    paths = sorted(p for p in RUN.rglob('*') if p.is_file()) + [SCRIPT,Path(__file__).resolve(),REPORT]
    manifest = RUN/'tables/output_manifest.csv'
    write_csv(manifest,[record(p) for p in paths])
    with seal.open('x',encoding='utf-8') as f:
        json.dump(dict(task='MA-ID-TPEX-COMPETE-01',executor_status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',
                       utc=now,input_snapshots_unchanged=unchanged,preserved_failure_artifacts=retained,
                       output_manifest=record(manifest),seal_self_hash_included=False,
                       scientific_results='NOT_EXECUTED',retry_executed=False),f,ensure_ascii=False,indent=2)
    print(json.dumps(dict(input_unchanged=unchanged,report=str(REPORT),seal=record(seal),manifest=record(manifest)),ensure_ascii=False))

if __name__ == '__main__':
    main()
