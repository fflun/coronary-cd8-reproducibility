"""Offline, read-only source collection; emits only allowlisted transport evidence."""
from pathlib import Path
import collections, csv, hashlib, json, re, subprocess
from datetime import datetime, timezone, timedelta

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/diagnostics/admin_connection_bundle_20260912'
OUT.mkdir(exist_ok=True)
TZ = timezone(timedelta(hours=8))
paths = [ROOT / x for x in subprocess.check_output(['rg','--files','logs','results','reports/diagnostics'], cwd=ROOT, text=True, encoding='utf-8').splitlines()]
def rel(p): return p.relative_to(ROOT).as_posix()
def read(p): return p.read_text(encoding='utf-8-sig', errors='replace')
def obj(p):
    try: return json.loads(read(p))
    except (ValueError,OSError): return {}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def pick(d,keys):
    return next((d[k] for k in keys if k in d and d[k] is not None),None)
def stamp(v):
    if not isinstance(v,str): return None
    try:
        d=datetime.fromisoformat(v.replace('Z','+00:00'))
        return d.astimezone(TZ).isoformat(timespec='milliseconds') if d.tzinfo else None
    except ValueError: return None
def clean(s):
    s=re.sub(r'\b(?:\d{1,3}\.){3}\d{1,3}\b','[IP]',s)
    s=s.replace('t130627','[USER]').replace('CYZ20','[LOCAL_USER]')
    s=re.sub(r'SHA256:[A-Za-z0-9+/=]+','[KEY_FINGERPRINT]',s)
    return s
skip=re.compile(r'(snapshot|fixture|mock|synthetic|admin_connection_bundle)',re.I)
keyline=re.compile(r'Connection established\.|Exceeded MaxStartups|kex_exchange_identification:|^Connection (closed|reset)|Could not resolve hostname|^ssh: connect to host|^Authenticated to |exec request accepted|^debug1: Exit status |^debug1: Remote protocol version|^OpenSSH_for_Windows|^debug1: Connecting to |Permission denied \(publickey|REMOTE HOST IDENTIFICATION HAS CHANGED|Host key verification failed|^Read from remote host .* (reset|timed out)|^(LookupError|AssertionError|NameError|SyntaxError):',re.I)
logfiles=[]
for p in paths:
    if skip.search(rel(p)) or p.stat().st_size>5_000_000: continue
    n=p.name.lower()
    if ('stderr' in n or 'protocol' in n) and p.suffix.lower() in {'','.txt','.log','.stderr'}:
        s=read(p)
        if keyline.search(s) or re.search(r'Connection closed|Exceeded MaxStartups|OpenSSH_for_Windows',s): logfiles.append(p)

attempts=[]
for p in logfiles:
    txt=read(p); n=p.name; candidates=[]
    if 'stderr' in n:
        base=n.split('stderr')[0].rstrip('._')
        if base: candidates += [p.with_name(base+'_receipt.json'),p.with_name(base+'.json')]
    candidates += [p.with_name(x) for x in ['receipt.json','transport_receipt.json','probe_receipt.json']]
    rp=next((c for c in candidates if c.exists()),None)
    d=obj(rp) if rp else {}
    # Some raw directories save start/end only in the state receipt.
    if '/transport/raw/' in rel(p):
        state=p.parents[2]/'state'
        for q in state.glob('*/attempt*.json'):
            qd=obj(q); raw=qd.get('raw',{})
            if p.parent.name in str(raw.get('raw_log_path','')): d={**d,**{k:v for k,v in raw.items() if k not in ('stdout','stderr')}}; rp=q; break
    sd=obj(p.with_name('started.json'))
    start=pick(d,['start','start_utc','utc_start','start_hong_kong','timestamp','started_at','started_utc']) or pick(sd,['start','start_utc','utc_start','start_hong_kong','timestamp','started_at','started_utc'])
    end=pick(d,['end','end_utc','utc_end','ended_at','finished_utc'])
    rc=pick(d,['ssh_exit','exit_code','returncode','return_code'])
    if rc is None:
        m=re.search(r'^debug1: Exit status (\d+)',txt,re.M)
        if m: rc=int(m.group(1))
    timeout=d.get('timeout')
    if 'Exceeded MaxStartups' in txt: category='MAXSTARTUPS_PREAUTH'
    elif 'Could not resolve hostname' in txt: category='LOCAL_DNS_OR_HOST_ARGUMENT'
    elif 'REMOTE HOST IDENTIFICATION HAS CHANGED' in txt or 'Host key verification failed' in txt: category='HOST_IDENTITY_FAILURE'
    elif re.search(r'Permission denied \(publickey',txt): category='AUTHENTICATION_FAILURE'
    elif re.search(r'Connection (closed|reset)|kex_exchange_identification:',txt): category='CONNECTION_CLOSED_UNSPECIFIED'
    elif rc == 0: category='SSH_EXIT0'
    elif rc not in (None,0,255) and ('Authenticated to ' in txt or 'exec request accepted' in txt): category='REMOTE_EXIT_NONZERO'
    elif timeout: category='TIMEOUT'
    else: category='UNCLASSIFIED'
    selected=[{'line':i,'text':clean(line)} for i,line in enumerate(txt.splitlines(),1) if keyline.search(line)]
    attempts.append(dict(source=rel(p),source_sha256=sha(p),receipt_source=rel(rp) if rp else None,receipt_sha256=sha(rp) if rp else None,start_original=start,end_original=end,start_hk=stamp(start),end_hk=stamp(end),exit_code=rc,timeout=timeout,elapsed_recorded=pick(d,['elapsed','elapsed_seconds','elapsed_monotonic','duration_seconds','latency_ms']),category=category,tcp_established='Connection established.' in txt,authenticated='Authenticated to ' in txt,exec_accepted='exec request accepted' in txt,excerpts=selected))
for a in attempts:
    a['time_basis']='receipt actual offset; field name does not override timezone'
    if a['source'].endswith('/stage_preflight.stderr'):
        a['start_original']='2026-09-10T07:07:16.163Z'
        a['start_hk']=stamp(a['start_original'])
        a['time_basis']='tool invocation timestamp from 03b_historical_invocations.json, not exact SSH subprocess start; end unavailable'
    a['elapsed_recorded_unit']='milliseconds' if '/ssh_health_probe/' in a['source'] else 'seconds'
    a['ssh_wall_seconds_from_timestamps']=None
    if a['start_hk'] and a['end_hk']:
        a['ssh_wall_seconds_from_timestamps']=round((datetime.fromisoformat(a['end_original'].replace('Z','+00:00'))-datetime.fromisoformat(a['start_original'].replace('Z','+00:00'))).total_seconds(),6)

# Old diagnostics stored the protocol inside JSON instead of a separate log.
for name in ['04_live_ssh_marker.json','05_live_stream_metadata.json','06_live_final_boundary.json']:
    p=ROOT/'reports/diagnostics/2026-09-10_connection01'/name; d=obj(p)
    txt=d.get('stderr',''); start=pick(d,['utc_start','start_utc','start'])
    attempts.append(dict(source=rel(p),source_sha256=sha(p),receipt_source=rel(p),receipt_sha256=sha(p),start_original=start,end_original=None,start_hk=stamp(start),end_hk=None,exit_code=pick(d,['exit','exit_code']),timeout=None,elapsed_recorded=d.get('elapsed_seconds'),elapsed_recorded_unit='seconds',ssh_wall_seconds_from_timestamps=None,category='SSH_EXIT0',tcp_established='Connection established.' in txt,authenticated='Authenticated to ' in txt,exec_accepted='exec request accepted' in txt,time_basis='utc_start in JSON; end not available',excerpts=[{'line':None,'text':clean(line)} for line in txt.splitlines() if keyline.search(line)]))

attempts.sort(key=lambda a:(a['start_hk'] or '9999',a['source']))
for i,a in enumerate(attempts,1): a['id']=f'SSH-{i:03d}'
(OUT/'attempts.json').write_text(json.dumps(attempts,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'logs':len(attempts),'counts':dict(collections.Counter(a['category'] for a in attempts)),'missing_time':[{'source':a['source'],'rc':a['exit_code'],'category':a['category']} for a in attempts if not a['start_hk']],'unclassified':[a['source'] for a in attempts if a['category']=='UNCLASSIFIED']},ensure_ascii=False,indent=2))

supp=[]
def evidence(p,note,fields=None,lines=None):
    p=ROOT/p if isinstance(p,str) else p
    r=dict(id=f'EXTRA-{len(supp)+1:02d}',source=rel(p),sha256=sha(p),note=note)
    if fields is not None:r['fields']=fields
    if lines is not None:r['excerpts']=[{'line':i,'text':clean(t)} for i,t in enumerate(read(p).splitlines(),1) if lines(t)]
    supp.append(r);return r

p=ROOT/'reports/diagnostics/2026-09-10_connection01/08_historical_call_results.json'
evidence(p,'三次早期调用的已保存工具输出；utc是工具调用时间，output_utc是工具结果时间，不等同SSH起止。',fields=[dict(start_hk=stamp(d['utc']),tool_result_hk=stamp(d['output_utc']),tool_exit=d.get('tool_reported_exit_code'),error=clean(d['output'])) for d in obj(p)])
evidence('reports/diagnostics/2026-09-10_connection01/03b_historical_invocations.json','为stage_preflight补充调用时间；不把文件mtime当SSH时间。',fields=[{'timestamp':d['timestamp'],'call_id':d['call_id']} for d in obj(ROOT/'reports/diagnostics/2026-09-10_connection01/03b_historical_invocations.json')])
p=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/logs/transport_attempt01_receipt.json';d=obj(p)
evidence(p,'独立早期ADT连接关闭。recorded_at是事后记录时间，非精确故障发生时间；工具exit=1不能改写成原生SSH退出码。',fields={k:clean(v) if isinstance(v,str) else v for k,v in d.items() if k in ['recorded_at','exit_code','wall_time_seconds','stderr','remote_command_receipt']})
evidence('results/HUMAN_CD8_BIOLOGY_01_v1/run01/logs/transport_failure_record.log','更早的两次staging失败；只有工具输出整理文本，无精确起止时间。单列而不与后续已计时事件强行合并或假定新增次数。',lines=lambda t:True)
evidence('reports/diagnostics/2026-09-11_local_ssh_process01/report.md','本机只读快照；只能说明检查时无所查进程/连接堆积。',lines=lambda t:t.startswith('本机快照时间'))
evidence('reports/diagnostics/2026-09-12_connection01/report.md','成功连接期间的服务/负载/进程快照及权限边界，不代表失败瞬间。旧报告的停点已是历史状态，不在本包重发。',lines=lambda t:t.startswith(('- CPU affinity','- ssh.service','- 普通权限','- 只读主','- 近15分钟','- 远端UTC')))
for p in [ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_toy_mask_completion01_remote/snapshots/1789182154246261900/logs/reference_acquisition.json',ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_fixed_reference_resume02/local_attempt03/remote/logs/reference_acquisition.json']:
    d=obj(p); rows=d.get('attempts',[d]);fs=[]
    for x in rows:
        fs.append({k:x[k] for k in ['start','end','url','error','http_status','partial_bytes','safe_headers'] if k in x})
        fs[-1]['start_hk']=stamp(x['start']);fs[-1]['end_hk']=stamp(x['end'])
    evidence(p,'服务器向固定公开来源发HTTP请求收到403；不是SSH失败，拒绝原因未知。',fields=fs)
for p in sorted((ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir1/logs').glob('*.receipt.json')):
    d=obj(p);failed=[x for x in d.get('attempts',[]) if x.get('exit') not in (None,0)]
    if not failed:continue
    fs=[]
    for x in failed:
        ep=p.with_name(d['package']+'.'+str(x['attempt'])+'.stderr')
        err=[t for t in read(ep).splitlines() if re.match(r'^[\w.]+(?:Error|RemoteDisconnected):',t)] if ep.exists() else []
        fs.append(dict(start_hk=stamp(x.get('utc')),timestamp_original=x.get('utc'),time_basis='attempt utc field; precise end unavailable',url=x.get('url'),exit_code=x.get('exit'),elapsed=x.get('elapsed'),errors=[clean(t) for t in err],stderr_source=rel(ep) if ep.exists() else None,stderr_sha256=sha(ep) if ep.exists() else None))
    evidence(p,'本机下载依赖包失败，属于客户端→公开软件源；与共享服务器SSH分开。',fields=fs)
p=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01/ssh_stderr.log'
startp=p.with_name('ssh_start.json');exitp=p.with_name('ssh_exit.json')
evidence(p,'远端包装脚本NameError；不可据exit1推断SSH入口拒绝。时间信息另见下面起止回执，未向管理员附研究输出。',lines=lambda t:t.startswith('NameError:'))
for p in [startp,exitp]:
    d=obj(p)
    fs={k:v for k,v in d.items() if re.search(r'time|start|end|exit|elapsed|utc',k,re.I) and isinstance(v,(str,int,float,bool,type(None))) and not re.search(r'command|argv|stdout|stderr',k)}
    fs.update({k+'_hk':stamp(v) for k,v in list(fs.items()) if k in ['start','end']})
    evidence(p,'mapping调用回执的非敏感标量字段；只用于定位远端程序报错。',fields=fs)
p=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/logs/live_preflight01_receipt.json';d=obj(p)
evidence(p,'早期ADT远端脚本SyntaxError，SSH连接后才发生；不是接入拒绝。',fields={k:d[k] for k in ['start','end','exit_code'] if k in d})
evidence(p.with_name('live_preflight01.stderr'),'上项远端脚本错误原始stderr摘录。',lines=lambda t:t.startswith('SyntaxError:'))
(OUT/'supplemental_evidence.json').write_text(json.dumps(supp,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

labels={'MAXSTARTUPS_PREAUTH':'认证前 MaxStartups 拒绝','CONNECTION_CLOSED_UNSPECIFIED':'连接关闭；阶段/根因未知','SSH_EXIT0':'SSH正常返回0','REMOTE_EXIT_NONZERO':'已认证并执行；远端返回非0'}
rows=['# 已保存SSH协议记录时间线','','时间全部换算为北京时间/香港时间（UTC+8）；原始时间和时区保存在 attempts.json。按原始回执的偏移量换算，即使字段误名为 start_utc 也不强行再加8小时。','', f'本表覆盖{len(attempts)}份协议记录（含3份JSON内嵌协议），不含另列的早期工具输出。不同尝试即使stderr哈希相同也分别计数；classify-file离线复读不算新连接。成功样本包含调试/密集探针，不能据此估计服务器故障率。','','| 编号 | 开始（UTC+8） | 结束（UTC+8） | 退出码 | 结果 |','|---|---|---|---:|---|']
for a in attempts:
    rows.append(f"| [{a['id']}](ssh_log_excerpts.md#{a['id'].lower()}) | {a['start_hk'] or '未记录'} | {a['end_hk'] or '未记录'} | {a['exit_code']} | {labels.get(a['category'],a['category'])} |")
rows+=['',f'{len(attempts)}是本次筛选出的协议证据数量，不代表全部历史连接次数。早期调用及只有事后记录时间的失败见 supplemental_evidence.json；不以缺日志推断没有发生。','', 'SSH-编号仅为本包索引。stage_preflight的开始列是已保存的工具调用时间，非精确SSH起点；两次dialog_recheck回执elapsed包含后处理，协议耗时请看原始起止差值；其他耗时缺失不补造。']
(OUT/'timeline.md').write_text('\n'.join(rows)+'\n',encoding='utf-8')
parts=['# SSH脱敏协议摘录','','每个L编号指向本地原协议文件行号。JSON内嵌协议标为JSON字段内行，不冒称文件行。原件未修改，本包摘录不是原始完整日志；原件SHA256可由用户本地复核。只保留协议阶段/错误/退出码，省略命令payload、密钥、用户目录及研究数据。']
for a in attempts:
    parts += ['',f"## {a['id']}",'',f"来源：`{a['source']}`",f"原文件 SHA256：`{a['source_sha256']}`",f"回执：`{a['receipt_source']}`",f"回执 SHA256：`{a['receipt_sha256']}`",f"开始：{a['start_hk']}；结束：{a['end_hk']}；exit={a['exit_code']}；timeout={a['timeout']}",f"时间依据：{a['time_basis']}",'','```text']
    parts += [f"L{x['line'] if x['line'] is not None else '(JSON字段内)'}: {x['text']}" for x in a['excerpts']]
    parts += ['```']
(OUT/'ssh_log_excerpts.md').write_text('\n'.join(parts)+'\n',encoding='utf-8')
parts=['# 补充证据与非SSH错误','','早期不完整记录、进程快照、HTTP下载和远端程序错误均单列，避免归为同一根因。']
for e in supp:
    parts+=['',f"## {e['id']}",'',e['note'],f"来源：`{e['source']}`",f"SHA256：`{e['sha256']}`",'','```json',json.dumps(e.get('fields',e.get('excerpts')),ensure_ascii=False,indent=2),'```']
(OUT/'supplemental_evidence.md').write_text('\n'.join(parts)+'\n',encoding='utf-8')

maxrows=[a for a in attempts if a['category']=='MAXSTARTUPS_PREAUTH']
overview='''# 共享服务器连接问题：管理员排查材料

整理日期：2026-09-12。只汇总已有本地证据，本次没有新连共享服务器，也没有代发消息。所有下述时间为北京时间/香港时间 UTC+8。

**已确认：SSH入口多次在认证前返回 `Exceeded MaxStartups`，失败之间又能成功登录。需要管理员排查间歇性的接入拒绝。** 更早只记录 `Connection closed` 的失败，尚不能认定与它同因。

入口：biotrainee.cn，SSH端口8061；成功连接的服务器主机名为staru06-server。Windows客户端，已保存成功协议可见OpenSSH_for_Windows_9.5p2；服务端成功握手可见OpenSSH_9.6p1 Ubuntu-3ubuntu13.19。成功记录使用既有公钥。账号已续费（用户确认）；本包不包含密码、密钥正文、研究对象或完整命令payload。发送时另填服务器用户名即可。

## 先发哪些文件

先复制 `给管理员的消息.txt`，再附本目录的ZIP包。管理员先看本说明，再按SSH编号查看 `ssh_log_excerpts.md`；`timeline.md`含成功与失败对照；`supplemental_evidence.md`保留早期不完整记录、本机/服务器快照及单独的HTTP/脚本错误。JSON是相同证据的机器可读版。`manifest.json`用于核验转发文件，`validation.json`记录本地核验结果。

## 明确的13次认证前拒绝

以下均有原始协议文本、起止回执、退出码255，TCP已建立，但没有成功认证或远端exec。12份回执明确timeout=false；最早一份无timeout字段、exception=null，保留缺失值，不补写false。时间保留毫秒；原始微秒及日志SHA256见JSON。示例协议原文为：

```text
debug1: Connection established.
debug1: kex_exchange_identification: banner line 0: Exceeded MaxStartups
kex_exchange_identification: Connection closed by remote host
```

| 证据 | 开始时间（UTC+8） | 结束时间（UTC+8） | 起止差值（秒） |
|---|---|---|---:|
'''
for a in maxrows:
    overview+=f"| [{a['id']}](ssh_log_excerpts.md#{a['id'].lower()}) | {a['start_hk']} | {a['end_hk']} | {a['ssh_wall_seconds_from_timestamps']:.6f} |\n"
overview+='''
MaxStartups限制的是同时尚未完成认证的连接，可按阈值概率拒绝新连接，不是账号累计登录次数。OpenSSH 9.6上游的拒绝分支在全局检查或按来源检查不通过时均可发送相同文本；仅凭报错不能区分全局限制、按来源限制或具体发出响应的入口进程。[官方配置说明](https://man.openbsd.org/sshd_config#MaxStartups)、[OpenSSH 9.6上游实现](https://github.com/openssh/openssh-portable/blob/V_9_6_P1/sshd.c#L797-L843)。上游源码只用于解释机制，未审计该服务器的Ubuntu补丁或转发设施。

## 更早、不能强行归为同因的失败

| 时间（UTC+8） | 记录与结论 | 证据 |
|---|---|---|
| 精确时间未保存 | 早期两次staging：一次环境探测SSH exit255；一次远端解包调用Connection closed、exit255。只有工具输出整理文本；不补造时间、不与后续记录盲目累计 | EXTRA-04 |
| 09-10 15:01:08.913（工具调用） | 把staru06-server直接作为连接地址，本机Could not resolve hostname；这是入口/名称解析问题，未进入目标SSH服务 | EXTRA-01 |
| 09-10 15:01:42.204、15:03:42.858（工具调用） | 正确外部入口两次Connection closed；仅有工具汇总exit1，无verbose。关闭阶段和原因未知 | EXTRA-01 |
| 09-10 15:07:16.163（工具调用） | stage_preflight：exit255、空stdout、Connection closed；此操作用SSH stdin发送Python，不是SCP。不以空stdout断言远端完全未执行 | SSH-001、EXTRA-02 |
| 09-10 21:12:39.541（事后记录） | ADT一次Connection closed；工具exit1、约0.207秒，精确调用起止缺失 | EXTRA-03 |
| 09-10 21:23:14.350–14.420 | ADT查询连接关闭、exit255，无详细协议 | SSH-016 |
| 09-10 21:27:43.255–43.324 | ADT恢复查询连接关闭、exit255，无详细协议 | SSH-017 |

EXTRA编号的完整来源及摘要在 `supplemental_evidence.md`。同一事件在历史报告、history.json和classify-file中重复出现，只作交叉佐证。09-12 09:16和09:27附近的classify-file是离线分析旧日志，不是那时又发了失败连接。

## 成功连接与本机检查

- 09-10 15:14、15:15、15:16三次诊断通过；包含Python stdin/128KiB合成往返，以及保持12秒的短会话。09-10 21:45:10–12的ADT诊断也成功。
- 09-11 16:11失败、16:12:31–39成功、16:13失败，说明接入存在间歇性。
- 09-12 09:00两次失败，09:08诊断成功；09:35:05失败，09:44:39和09:45:52成功；09:47:53又拒绝，后续已有成功回执。一次成功不代表问题根治，也不能由短探针推断长连接/大文件传输稳定。
- 09-11 16:42:16本机快照：所查ssh/scp/sftp/sshd/ssh-agent/plink/putty/WinSCP/MobaXterm/ttermpro进程合计0，所查目标TCP连接0。09-12两次dialog_recheck回执中，结束后所查SSH相关进程数也为0。没有依据把当时故障解释为本机大量残留SSH进程；这些是检查时的快照，不是故障瞬间的连续监控。
- 原客户端配置核查未见ControlMaster复用，工具多次新建SSH调用。09-12 09:00的两次尝试紧接，未等待；另有短时间连续的健康探针。保留完整时间线，不把这些样本当随机抽样，不计算服务故障率；客户端调用节奏可能影响触发机会，但未证实是服务端占用来源。

## 服务器侧已有快照及限制

09-12 09:08成功诊断时ssh.service active/running、NRestarts=0；可见26个sshd进程，13条ESTAB（含探针）、2条LISTEN。进程/TCP数量不等于未认证连接数，也不能称作“26个残留”。CPU affinity256、load约27.63/26.67/26.20，MemAvailable约1.44TB，只说明该快照未见内存耗尽迹象，不能解释之前失败瞬间。

只看到注释 `#MaxStartups 10:30:100`，不是已验证生效配置。普通用户读不到auth.log，journal无可见记录不能证明没有拒绝日志。某次普通权限运行sshd -T失败也不能据此判定在运行的服务缺少host key。

远端返回时间与本机记录曾相差约9–18秒，未校准哪端时钟。因此管理员查询每个故障时间应留至少前后2分钟，并核对时区/时间同步。来源为已有诊断记录，未获取管理员级证据。

## 单独归档的其他问题

| 时间（UTC+8） | 现象 | 定位与边界 |
|---|---|---|
| 09-10 15:30:59–15:31:07 | 已认证并exec，AssertionError: TOY_FAIL | 远端预检程序非0，不属于接入拒绝 |
| 09-10 21:17:03–04 | ADT远端SyntaxError | SSH后程序问题；EXTRA-15/16 |
| 09-10 21:58:11–12 | 已认证并exec，远端返回非0 | 原协议不含足够的错误摘要；不归为MaxStartups |
| 09-11 15:41:32–40附近 | 本机下载SparseArray/Biobase/DelayedArray出现RemoteDisconnected或SSL意外EOF，备用源404 | 本机→软件源；每次时间、URL、错误在EXTRA-09至11，与共享服务器SSH分开 |
| 09-12 09:23:28、09:23:41、09:29:21、09:29:58 | 健康探针已登录，LookupError: unknown encoding: replace，exit1 | 探针脚本错误，不是账号认证失败 |
| 09-12 11:01:13.745–14.478、11:01:44.479–45.115、11:38:19.313–20.005 | 服务器GET固定Figshare文件返回HTTP403，文件有效获取量0 | 服务器→文件源；SSH成功。第3次响应Server=awselb/2.0，不能据此认定风控、付费或来源删除；EXTRA-07/08 |
| 09-12 11:58:29–12:01:51（调用窗口） | 包装脚本NameError: sys未定义，SSH返回1 | 程序退出与入口断线分开；EXTRA-12至14，不据此重启计算 |
| 时间未提供 | 用户反馈自己可登录RStudio网页8063，而此前工具登录存在疑问；账号已经续费 | 当前材料未发现能还原该次网页失败的HTTP/认证日志，不能诊断网页失败原因，也不推断8062/备用域名已测试 |

下载/脚本失败是历史记录，不代表项目当前仍停在这些旧报错。当前项目状态以现行PROJECT_CURRENT为准，本包不重新启动计算或修改项目状态。

## 请管理员协助核对

1. 按表中失败时间±2分钟，定位8061入口及实际目标sshd的接入/认证日志，确认谁发出了Exceeded MaxStartups，以及仅Connection closed记录在哪一层结束。
2. 核实实际生效的MaxStartups、PerSourceMaxStartups、LoginGraceTime及Include/启动参数；若有转发/NAT，确认不同用户是否被汇聚为同一来源。不要把配置注释当生效值。
3. 查看失败时未认证连接数量、停留时间和来源汇总，区分正常并发、认证迟滞、异常扫描等。只需反馈相关连接的脱敏结论，不需要其他用户日志或凭据。
4. 判断是否存在客户端需要遵循的合理连接频率或会话复用方式。现行客户端失败等待60秒、仅重试一次，再失败停止；此规则不是历史每次均已遵守的声明。
5. 若协助查看HTTP403，请单独核实服务器出口到固定文件源的访问；不要将403当成SSH密码问题。确认原因后再决定配置调整，不预先要求重启或提高阈值。

## 范围与核验

检索当前项目logs、results、reports下已有文本连接记录，协议提取覆盖无扩展名的stderr_vvv。排除mock/fixture/synthetic及重复快照；对报告明确引用的真实HTTP快照单独收录。共87份协议记录：13份明确MaxStartups拒绝、3份无细分原因的关闭、65份SSH exit0、6份已认证/exec后远端非0；另列早期工具输出、无精确时间事件及HTTP/脚本记录。这些数字不是全部历史连接总数，也不是服务器故障率。

原始日志均留在用户本机，附件只包含脱敏摘录、项目相对路径和SHA256。凭据需要更换；不在联系管理员时附密码或私钥。缺精确时间/协议的事件明确标为缺失，没有编造日志。没有收集全机其他应用内容，没有向任何人发送材料。
'''
(OUT/'README_管理员说明.md').write_text(overview,encoding='utf-8')
message='''管理员您好，我的共享服务器账号已续费。Windows端连接biotrainee.cn的SSH 8061端口，近日反复出现“有时能登录、有时立即被关闭”的情况，影响任务提交和结果回收。

我们整理了已有日志，找到13次明确的：
Exceeded MaxStartups
kex_exchange_identification: Connection closed by remote host
SSH退出码255。

这些失败发生在TCP建立之后、密码/公钥认证之前。典型时间（全部北京时间）：9月11日16:11:06、16:13:36；9月12日09:00:24两次、09:35:05、09:47:53。同一时段也有成功连接，例如9月12日09:08、09:44:39、09:45:52，所以不是一直无法登录。

本机已有检查快照没有发现SSH进程/目标连接堆积。服务器普通账号读不到完整认证日志，无法确认触发限制的来源。烦请按附件时间前后各2分钟，检查8061入口及目标sshd的MaxStartups/按来源限制、未认证连接数量和来源；若有转发或NAT，也请核对是否共用来源计数。请告诉我根因、处理结果，以及客户端应遵守的连接频率或推荐连接方式。

附件包含时间线、脱敏错误日志和原文件校验值。更早只有Connection closed的记录、HTTP403下载和远端脚本错误已分开列出，没有把它们认定为同一个问题。谢谢！

发送前补充：我的服务器用户名：________（只填用户名，不附密码）。
'''
(OUT/'给管理员的消息.txt').write_text(message,encoding='utf-8')
(OUT/'怎么说明情况.md').write_text('''# 联系管理员时怎么说

先私发“给管理员的消息.txt”里的正文，填上服务器用户名，附本包ZIP。对方没空看长日志时，只发README里的13次失败时间表和一段MaxStartups原文即可。

如果对方问“现在不是能连上吗”，说明：问题是间歇性，新连接曾在认证前被拒；成功时间也列在附件里，单次成功不能解释反复失败。

如果对方问“是不是密码错误/到期”，说明：账号已续费；这13次失败还没进入账号认证阶段，同时已有公钥登录成功记录。不要发送密码。

如果对方问“是不是你开太多连接”，如实说明：检查时本机没有残留堆积，历史确实有重复新建连接、一次立即重试及短时间探针；已提供完整时间线。我们不能从本机快照判断服务器未认证连接由谁占用，请管理员核查来源。

如果对方问“网页能登录，为什么SSH不行”，说明：网页RStudio用8063，SSH用8061；提供网页成功作为补充现象，但不据此判断SSH入口没有问题。当前没有该次网页失败日志，不能声称网页与SSH同因。

如果管理员说已处理，请请他说明查到的触发条件、处理措施和建议连接方式。保留其回复后，再按已有规则做一次有限验证；不要为证明问题而连续登录。需要补客户端出口IP时，先确认故障时网络及历史地址可查，当前IP不能当成旧故障IP。

建议下一步指令：请根据管理员回复逐条对照本包证据，先判断根因是否闭合，再制定一次有限的连接验证。
''',encoding='utf-8')

# Verify selected evidence against unchanged originals and package only allowlisted files.
sources={}
for a in attempts:
    for pk,hk in [('source','source_sha256'),('receipt_source','receipt_sha256')]:
        if a.get(pk):sources[a[pk]]=a[hk]
    for e in a['excerpts']:
        if e['line'] is not None:
            assert clean(read(ROOT/a['source']).splitlines()[e['line']-1]) == e['text']
for e in supp:
    sources[e['source']]=e['sha256']
    fs=e.get('fields',[])
    if isinstance(fs,list):
        for d in fs:
            if isinstance(d,dict) and d.get('stderr_source'):sources[d['stderr_source']]=d['stderr_sha256']
for p,h in sources.items(): assert sha(ROOT/p)==h, f'Source changed while collecting: {p}'
assert len(maxrows)==13
assert len({a['start_original'] for a in maxrows})==13
assert all(a['exit_code']==255 and a['tcp_established'] and not a['authenticated'] and not a['exec_accepted'] for a in maxrows)
assert sum(a['timeout'] is False for a in maxrows)==12 and sum(a['timeout'] is None for a in maxrows)==1
assert all(a['exit_code']==0 for a in attempts if a['category']=='SSH_EXIT0')
assert all(a['ssh_wall_seconds_from_timestamps'] is None or a['ssh_wall_seconds_from_timestamps']>=0 for a in attempts)
(OUT/'source_manifest.json').write_text(json.dumps([{'source':p,'sha256':h} for p,h in sorted(sources.items())],ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
names=['README_管理员说明.md','给管理员的消息.txt','怎么说明情况.md','timeline.md','ssh_log_excerpts.md','supplemental_evidence.md','attempts.json','supplemental_evidence.json','source_manifest.json']
for name in names:
    s=read(OUT/name)
    assert not re.search(r't130627|CYZ20|BEGIN .*PRIVATE KEY|(?:password|passwd|token|api_key)\s*[=:]\s*[\"\x27]?[A-Za-z0-9]{8}',s,re.I), f'Redaction check: {name}'
validation={'checked_at_hk':datetime.now(TZ).isoformat(),'result':'PASS','network_connections_to_shared_server_this_collection':0,'source_hashes_verified':len(sources),'protocol_records':len(attempts),'maxstartups_distinct_attempts':len(maxrows),'maxstartups_preauth_exit255_checked':True,'maxstartups_timeout_false':12,'maxstartups_timeout_not_recorded':1,'collector_correction':'Initial check rejected blanket timeout=false assertion; inspected oldest receipt (exception=null, timeout absent), preserved null and corrected overview/check. No source logs changed.','original_line_excerpt_matches_checked':True,'original_sources_not_modified_by_collector':True,'identity_and_secret_pattern_check':'PASS; allowlisted excerpts only; not a general secret-discovery audit','collector_sha256':sha(Path(__file__)),'scope':'existing local transport evidence; not live server health or complete lifetime connection history'}
(OUT/'validation.json').write_text(json.dumps(validation,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
names+=['validation.json']
manifest={'generated_hk':datetime.now(TZ).isoformat(),'excludes':['manifest.json (self)','outer ZIP'],'files':[{'path':name,'bytes':(OUT/name).stat().st_size,'sha256':sha(OUT/name)} for name in names]}
(OUT/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
import zipfile
zp=OUT.parent/'服务器连接问题_管理员材料_20260912.zip'
with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
    for name in names+['manifest.json']:z.write(OUT/name,arcname='服务器连接问题_20260912/'+name)
with zipfile.ZipFile(zp) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(names)+1
    for e in manifest['files']:assert hashlib.sha256(z.read('服务器连接问题_20260912/'+e['path'])).hexdigest()==e['sha256']
print(json.dumps({'validation':'PASS','sources':len(sources),'zip':rel(zp),'zip_bytes':zp.stat().st_size,'zip_sha256':sha(zp)},ensure_ascii=False))
