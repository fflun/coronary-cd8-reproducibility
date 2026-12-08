from pathlib import Path
import json,hashlib,datetime
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
f=json.loads((D/'preflight/input_pre.json').read_text(encoding='utf-8'));checks=[]
for x in f['inputs']:
 p=Path(x['path']);checks.append({'path':str(p),'sha256':sha(p),'unchanged':sha(p)==x['sha256'] and p.stat().st_size==x['bytes']})
def write(n,x):
 with (D/n).open('x',encoding='utf-8') as o:json.dump(x,o,ensure_ascii=False,indent=2)
write('preflight/input_post.json',{'checks':checks,'all_unchanged':all(x['unchanged'] for x in checks)})
report='''# ENV-IR2 执行返回证据

PARTIAL / ENVIRONMENT OR MAPPING BLOCKED — SCIENCE NOT STARTED

## 已验证

202项冻结输入校验，13个源码包完整tar/DESCRIPTION/SHA及适用的官方PACKAGES MD5校验完成。三个用户Downloads包未重新下载，原件保留。本轮使用当前行政AGENTS/STATUS冻结值，不回写旧freeze。

SSH01被服务器明确Exceeded MaxStartups拒绝，实际等待60.0158秒。SSH02成功且确认旧PID2180575/2180576退出、无同run重复进程、旧phase=environment。暂存字节hash正确。

## 实现错误及影响

执行者使用str(Windows Path.relative_to)生成运输键，sources反斜杠在Linux成为文件名的一部分。R按正常POSIX路径寻找package_manifest.json失败，audit实际exit1。尚未执行依赖DAG审计、安装、toy或真实对象读取。

完整链定位：冻结任务及202输入正确 → 源码包正确 → 运输键平台分隔符错误 → R清单不可见 → 环境预检未执行 → 正式科学计算未开始。该错误不是用户输入缺失，也不是作者算法或生物学失败。

最小修正脚本已准备：保留错误名称文件，逐项校验hash后复制为POSIX名称，仅重做原无对象依赖审计并隔离audit02日志。但是SSH03再次被Exceeded MaxStartups拒绝，修正未在服务器执行。

## 当前边界

本周期3/3连接额度关闭；没有刷新预算。0安装、0toy、0RDS读取、0mapping、0身份升级，未改STATUS。没有可继续解释的科学结果。原件/错误日志保留。

## 证据路径

- preflight/input_pre.json、input_post.json：本轮冻结保全。
- sources/package_manifest.json：13包与依赖边输入。
- logs/ssh01、ssh02、ssh03：UTC、SSH实际exit、原协议日志；ssh02/snapshot含暂存hash和audit真实exit/stderr。
- scripts清单见script_manifest.json；env_ir2_path_repair脚本为PREPARED / NOT EXECUTED，不是修复成功。
- output_manifest.json列本地证据hash；本包不是完整原科学任务交付。

建议下一步指令：验收具体工程阻断，裁决保留式路径修复与受限后续连接；不改变科学方法。
'''
(D/'executor_evidence_report.md').write_text(report,encoding='utf-8')
write('script_manifest.json',[{'path':str(p),'sha256':sha(p)} for p in sorted((ROOT/'scripts/atlas').glob('HUMAN_CD8_REFERENCE_MAP_01_env_ir2*'))])
write('final_phase_status.json',{'status':'PARTIAL / ENVIRONMENT OR MAPPING BLOCKED','science':'NOT_STARTED','ssh_attempts':3,'installed_packages_this_attempt':0,'RDS_reads':0,'path_fix':'PREPARED_NOT_EXECUTED','frozen_inputs_unchanged':all(x['unchanged'] for x in checks),'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
files=[{'path':p.relative_to(D).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(D.rglob('*')) if p.is_file()]
write('output_manifest.json',{'files':files,'self_hash_external':True});print(json.dumps({'checks':len(checks),'unchanged':all(x['unchanged'] for x in checks),'files':len(files),'manifest_sha256':sha(D/'output_manifest.json')}))
