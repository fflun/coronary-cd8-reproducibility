"""Seal a transport stop only. No SSH writes, extraction, expression or analysis."""
import json,csv,hashlib
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run01'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def write_csv(p,rows):
    with p.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def rec(p):return dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p))
def main():
    for sub in ['tables','logs']:(RUN/sub).mkdir(exist_ok=False)
    rows=json.loads((RUN/'transport/local_pre.json').read_text(encoding='utf-8'))
    checked=[]
    for r in rows:
        p=ROOT/r['path'];cp=RUN/'inputs'/r['path'];h=sha(p)
        checked.append(dict(path=r['path'],bytes_pre=r['bytes'],bytes_post=p.stat().st_size,sha256_pre=r['sha256'],sha256_post=h,staged_copy_sha256=sha(cp),unchanged=p.stat().st_size==r['bytes'] and h==r['sha256']==sha(cp)))
    write_csv(RUN/'tables/input_pre_post.csv',checked)
    archive=RUN/'transport/input_bundle.tar';remote_archive='1bd0b5d5f324ca17a69b2bd044d66f8894375ca46f3dfddb63da521ea4c95b45'
    assert sha(archive)==remote_archive,'Archive discrepancy at sealing'
    evidence=[
        dict(check='45 original local input manifest files',status='PASS',detail='All matched frozen bytes and SHA256 before staging'),
        dict(check='Local controls and staged copies pre/post',status='PASS' if all(r['unchanged'] for r in checked) else 'FAIL',detail=f'{sum(r["unchanged"] for r in checked)}/{len(checked)} unchanged'),
        dict(check='Server identity',status='VERIFIED_READ_ONLY',detail='biotrainee.cn:8061; staru06-server; t130627'),
        dict(check='Authoritative RDS raw-file integrity',status='PASS',detail='212601105 bytes; MD5 43e1d7f3fd37b75de44a2062cea99570; SHA256 52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634 verified before staging and SHA256 after stop; RDS not deserialized'),
        dict(check='Remote archive transfer',status='HASH_MATCH',detail=f'42117120 bytes locally; local and remote SHA256 {remote_archive}; archive not extracted'),
        dict(check='SSH transport',status='INTERRUPTED',detail='Initial read-only environment probe exit255; same probe later exit0. Subsequent archive extraction SSH call exit255: Connection closed by 180.157.101.184 port8061. No inference about exact network/server cause.'),
        dict(check='Remote extraction',status='NOT_COMPLETED',detail='Post-stop read-only inventory: task root exists; inputs and tables directories absent. No extraction retry.'),
        dict(check='RDS layer/barcode/membership/program prelock',status='NOT_EXECUTED',detail='File hash validation is not expression layer or full key QC'),
        dict(check='Proportion,function,robustness,figures',status='NOT_EXECUTED',detail='No new numeric results; not a biological null or disease-negative finding'),
        dict(check='Frozen object/membership/STATUS',status='UNCHANGED',detail='No RDS or membership write, matching or scoring; local pre/post closure; no Mouse access'),
    ]
    write_csv(RUN/'tables/execution_QC.csv',evidence)
    now=datetime.now(timezone.utc).isoformat()
    with (RUN/'logs/transport_failure_record.log').open('x',encoding='utf-8') as f:
        f.write('Tool-output-derived failure record; not an original process-stream capture.\n')
        f.write('Attempt1 stage_v1.py line23 environment probe: subprocess.CalledProcessError, SSH exit255. No local/remote run dir yet.\n')
        f.write('Read-only diagnostics: hostname and identical environment probe successful; expected R packages present.\n')
        f.write('Attempt2 unchanged stage_v1.py: local snapshots and remote archive created; line38 tar-extraction SSH invocation failed: Connection closed by 180.157.101.184 port8061; exit255.\n')
        f.write('Stopped; no third staging invocation and no analysis/RDS read. Post-stop read-only check confirms archive hash matches, remote inputs/tables absent, RDS hash unchanged.\n')
    with (RUN/'logs/sealed.log').open('x',encoding='utf-8') as f:f.write(now+' RETURN / INPUT OR IMPLEMENTATION CONFLICT — staging transport interrupted; scientific task incomplete; no automatic restart.\n')
    report=ROOT/'reports/HUMAN-CD8-BIOLOGY-01_executor_evidence_v1.md'
    with report.open('x',encoding='utf-8') as f:
        f.write(f'''# HUMAN-CD8-BIOLOGY-01 v1 — EXECUTOR RETURN EVIDENCE PACKAGE

## Task / Execution status

**RETURN / INPUT OR IMPLEMENTATION CONFLICT**

Execution status: PARTIAL（预检和上传已完成；staging传输中断，正式分析NOT_EXECUTED）。这是任务书终态下的输入交付/执行中断，**不是已证明的输入内容冲突或方法学失败**。

## What was done / Inputs

完整读取冻结任务书并核验45项原manifest输入；taskbook SHA256 `2a3b4e9d650c4824bd546b8f495157a786df25bdd9c5996d6519b654cc4f8962`。读取指定定义来源，未执行旧08/09/10/17脚本。核验B1主参照必须过滤primary_1to5的规范，但未运行正式键/角色闭合计算。

Live SSH确认`biotrainee.cn:8061`、`staru06-server`、`t130627`。权威RDS文件仍存在，尺寸212601105 bytes，MD5 `43e1d7f3fd37b75de44a2062cea99570`，SHA256 `52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634`；停止后SHA256仍一致。只进行了文件hash读取，**未readRDS/读取表达层**。

## Key results / QC

本地{len(checked)}项控制及输入快照与对应staged copies前后完全一致：{sum(r['unchanged'] for r in checked)}/{len(checked)}。STATUS未修改。原始冻结45输入和额外控制快照不是新增数据来源。

精确input_bundle.tar已上传；本地42117120 bytes，远端SHA256与本地同为`{remote_archive}`。远端根目录保留在`/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_BIOLOGY_01_v1/run01`；只读检查显示inputs及tables子目录尚不存在。未覆盖原B0/B1。

## Problems found / Changes from plan

第一次环境探测SSH返回255，未创建run目录；随后独立只读hostname及相同环境探测成功，未发现方法/输入冲突，因此尝试继续同一未启动分析的staging。第二次在已上传后、调用解包时SSH连接再次关闭（exit255）。此后立即停止，没有第三次staging或解包重试。

仅凭连接关闭不能确定网络或服务器端根因。后续只读连接仍可成功，故不得称服务器离线或RDS不存在。最初探测异常的stderr未被脚本保存，是日志完整性限制；保留工具返回的异常摘要，明确为工具输出转录而非原始stream。

任务使用数据质量检查流程区分了文件完整性与尚未执行的表达/键QC；未因传输异常改变科学方法。原计划R主执行脚本尚未编写或运行，程序依赖预锁、比例、功能轴、敏感性和图件均**NOT_EXECUTED**。不可写作NA生物学结果、无功能差异或疾病阴性。

## Outputs

- 本报告：`{report}`。
- `results/HUMAN_CD8_BIOLOGY_01_v1/run01/tables/input_pre_post.csv`：输入、STATUS和staged copy完整性。
- `tables/execution_QC.csv`：已验证/中断/未执行界限。
- `transport/local_pre.json`、`remote_environment.txt`、`input_bundle.tar`：现有staging证据；inputs/保留精确副本。
- `logs/transport_failure_record.log`、`sealed.log`、`seal.json`：失败说明及封存。
- `tables/output_manifest.csv`：完整证据文件路径、bytes、SHA256；manifest自身hash由seal记录。
- `scripts/atlas/HUMAN_CD8_BIOLOGY_01_stage_v1.py`：失败的传输脚本保持，不改后重跑。
- `scripts/atlas/HUMAN_CD8_BIOLOGY_01_return_seal_v1.py`：仅封存，无SSH写入或分析。

## Needs orchestrator decision

是否授权在保留本次失败证据和已上传同hash archive前提下，恢复传输/解包并从尚未完成的prelock开始。当前目录已存在，不自行绕过任务书目录保护或新建run02。必须先裁决恢复路径，不重定义127/473、B1 v1匹配、gene set、score、阈值或参照。

Human127/473及B1匹配保持；没有正式疾病推断或Mouse身份分析。未授权或进入任何下游。该包不是完整科学结果包。

## Recommended next action

建议下一步指令：请统筹者验收staging中断证据，裁决是否授权保留现有文件的传输恢复及执行路径；科学规则不变。

封存时间：{now}。
''')
    paths=sorted(p for p in RUN.rglob('*') if p.is_file())+[ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_stage_v1.py',Path(__file__).resolve(),report]
    manifest=RUN/'tables/output_manifest.csv';write_csv(manifest,[rec(p) for p in paths])
    with (RUN/'logs/seal.json').open('x',encoding='utf-8') as f:json.dump(dict(status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',execution='PARTIAL_STAGING_ONLY',utc=now,output_records=len(paths),manifest_sha256=sha(manifest),expression_read=False,analysis_executed=False,local_inputs_unchanged=all(r['unchanged'] for r in checked)),f,indent=2)
    print(json.dumps(dict(snapshots=len(checked),unchanged=all(r['unchanged'] for r in checked),outputs=len(paths),manifest_sha256=sha(manifest))))
if __name__=='__main__':main()
