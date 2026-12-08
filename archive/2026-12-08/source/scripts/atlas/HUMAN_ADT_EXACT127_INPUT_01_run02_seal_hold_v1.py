"""Seal local point-in-time transport HOLD; does not contact or stop remote processes."""
from pathlib import Path
import csv,json,hashlib,datetime,os
ROOT=Path(__file__).resolve().parents[2];os.chdir(ROOT)
OUT=Path('results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02')
REPORT=Path('reports/HUMAN-ADT-EXACT127-INPUT-01_executor_evidence_run02_v1.md')
def fp(p):
 p=Path(p);assert p.suffix.lower()!='.rds'
 return dict(path=p.as_posix(),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
pre=read(OUT/'inputs/input_pre.json');assert len(pre)==55
post=[]
for a in pre:
 b=fp(a['path']);assert a==b
 post.append(dict(path=a['path'],pre_bytes=a['bytes'],post_bytes=b['bytes'],pre_sha256=a['sha256'],post_sha256=b['sha256'],unchanged=True))
with (OUT/'tables/input_pre_post_transport_hold.csv').open('x',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(post[0]));w.writeheader();w.writerows(post)
launch=read(OUT/'logs/actual_launch.json');known=read(OUT/'logs/status01.stdout');pre_source=read(OUT/'logs/source_live_pre.json');failed=read(OUT/'logs/status02_receipt.json')
assert launch['launch']['pid']==662970 and known['read_started.json']['readRDS_calls']==1 and failed['exit_code']!=0
checkpoint=dict(task='HUMAN-ADT-EXACT127-INPUT-01',run='run02',status='HOLD / TRANSPORT_CONNECTION_UNAVAILABLE',recorded_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),remote_state='UNKNOWN_AFTER_READ_STARTED',known_remote_root='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02',known_supervisor_pid=662968,known_R_pid=662970,read_started_confirmed=True,read_finished='NOT_OBSERVED',extraction_complete='NOT_OBSERVED',exit_code='NOT_OBSERVED',source_pre_hash_verified=pre_source,source_post='NOT_OBSERVED',launch_count=1,RDS_reader_launch_count=1,remote_process_stopped_by_executor=False,automatic_reconnects_after_status02=0,collect_performed=False,protein_comparisons=0,STATUS_modified=False,frozen_inputs_unchanged=55)
with (OUT/'logs/transport_hold_checkpoint.json').open('x',encoding='utf-8') as f:json.dump(checkpoint,f,indent=2,ensure_ascii=False)
text='''# HUMAN-ADT-EXACT127-INPUT-01 run02 — 已启动后的传输HOLD

## Execution status

`HOLD / TRANSPORT_CONNECTION_UNAVAILABLE`；`REMOTE_STATE_UNKNOWN_AFTER_READ_STARTED`。

提取已实际启动，但没有取得完成、退出或source post回执。本包不是完整ADT输入提取包，不将通信失败写成源不存在或R计算失败。远端进程未被执行者终止，禁止未经状态核验重复launch/readRDS。

## Authority / inputs

原任务书及3527bytes run02附录完整读取；附录SHA256 4549b04c84661ac07b22ec6a2510499ad454471488e7f080aeb6f2bee5d99b3a，freeze SHA256 7ad68fbe0f63cb78a04b7180ddb11b2249f974f42b5c1378095262cee96bd1e6。55项保全pre/post通过；query/pair复用run01原字节与hash，无重新生成，11265/8735及127/473/126/1/630/60不变。run01/HOLD/reconnect/STATUS及旧结果未改。

## 已验证执行证据

- live host=staru06-server；唯一源/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds，619846545bytes，MD5 c50a5dab489cba5480310782128843c5与冻结历史一致，SHA256 5926ffed7450df0473e6c802c5ed9b85896ab01a728934171bd9ce557396c300。当前pre版本是真实现场hash，不是仅继承旧记录；post尚未取得。
- 源preflight时无相关提取进程，remote run02不存在；可用内存1424662056960bytes，affinity256，load约34.08/42.59/46.61。没有把共享服务器全部资源占为本任务预算。
- query/pair、panel、source pre及独立R/监督脚本stage逐件bytes/hash核验，implementation_lock在readRDS前建立。真实UTC2026-09-10T13:22:12.379746启动supervisor662968、R662970。1reader×1thread、预算8GiB，不并行加载。
- status01确认read_started，服务器R时间2026-09-10 21:22:25.155709，readRDS_calls=1。尚无read_finished证据，不能声称已完成唯一读取。
- 随后status02 SSH连接exit1，stderr=Connection closed by 180.157.101.184 port8061，没有新远端回执。立即停止重连，没有重复stage/launch或停止未知远端进程。

## Implementation issue retained

预检transport_v1全局替换SOURCE字符串时污染错误文本，远端Python解析失败，尚未执行hash/readRDS。原v1和live_preflight01.stderr保留；独立v2改为显式常量赋值并在本地compile后成功完成preflight。仅工程文本组装修正，不改query、marker或科学方法。后续status02是明确transport关闭，与前述parser error分开记载，不混为RDS/科学失败。

## Outputs / 当前缺口

本地root：results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/。输入保全、复用query/pair、implementation lock和required-output合同位于inputs/；live pre、传输stdout/stderr/receipts、actual launch、status01、status02及transport_hold_checkpoint位于logs/；55项保全结果为tables/input_pre_post_transport_hold.csv。

代码为scripts/atlas/HUMAN_ADT_EXACT127_INPUT_01_run02_transport_v1.py、transport_v2.py、driver_v1.py、extract_v1.R、supervisor_v1.py与seal_hold_v1.py，失败版本均保留。logs/transport_hold_manifest.json绑定此时全部本地证据及代码/报告，manifest不自引用；不代表未来远端文件已collect。

未取得/未核验：源对象结构/单位、实际source命中127/630、19marker counts/data导出、真零/缺层、source post、远端resource peak/exit及coverage。未生成protein空表凑完成。exact hits未知，不以旧121/600技术汇总作本次映射结果。没有蛋白组间比较、重归一化、评分、身份/疾病/Mouse分析或来源扩大。

## Recovery boundary / Controller decision

只能在接入恢复后先读取已知run02/logs的launch/read/extraction_complete/exit/supervisor_done/R_error，以及相关PID真实性；不可重复launch。若已完成则collect并只补QA/coverage/封包，不能为打包重读RDS。若发现真实key/unit/version冲突按原规则RETURN，不换对象补齐。原科学授权不变，当前等待接入恢复安排。

建议下一步指令：请统筹者确认接入窗口后授权读取已知run02回执；若提取已完成，仅收集与补齐原输入包，不重复读取RDS或扩大分析。
'''
with REPORT.open('x',encoding='utf-8') as f:f.write(text)
files=[p for p in OUT.rglob('*') if p.is_file()]+list(Path('scripts/atlas').glob('HUMAN_ADT_EXACT127_INPUT_01_run02_*_v1.*'))+[Path('scripts/atlas/HUMAN_ADT_EXACT127_INPUT_01_run02_transport_v2.py'),REPORT]
files=sorted(set(files));manifest=[fp(p) for p in files]
assert len(manifest)==len({x['path'] for x in manifest})
with (OUT/'logs/transport_hold_manifest.json').open('x',encoding='utf-8') as f:json.dump(dict(package_type='LOCAL_POINT_IN_TIME_TRANSPORT_HOLD_NOT_EXTRACTION_COMPLETE',required_artifacts=manifest,manifest_self_reference=False),f,indent=2,ensure_ascii=False)
assert all(fp(a['path'])==a for a in manifest)
print('HOLD checkpoint sealed:',len(manifest),'artifacts;55 inputs unchanged; do not relaunch PID662970.')
