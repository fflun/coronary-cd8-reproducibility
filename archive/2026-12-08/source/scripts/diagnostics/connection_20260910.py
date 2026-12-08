"""Bounded connection diagnosis. No scientific files or private key contents read."""
from pathlib import Path
import datetime as dt
import json, re, subprocess, sys, time, hashlib, ast

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/diagnostics/2026-09-10_connection01'
SOURCE = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight'
KNOWN = json.loads((SOURCE / 'transport_final.json').read_text(encoding='utf-8-sig'))['argv']
TARGET = KNOWN[-2]
PORT = KNOWN[KNOWN.index('-p')+1]
USER, HOST = TARGET.split('@', 1)
SSH = r'C:\WINDOWS\System32\OpenSSH\ssh.exe'

def safe(s):
    s = str(s)
    for value, replacement in [(TARGET, '[EXISTING_TARGET]'), (HOST, '[HOST]'), (USER, '[REMOTE_USER]'), (PORT, '[PORT]'), (str(Path.home()), '[LOCAL_HOME]')]:
        s = s.replace(value, replacement)
    s = re.sub(r'\b(?:\d{1,3}\.){3}\d{1,3}\b', '[IP]', s)
    s = re.sub(r'(?i)(SHA256:)[A-Za-z0-9+/=]+', r'\1[FINGERPRINT]', s)
    s = re.sub(r'(?i)(password|token|secret|passphrase)\s*[:=]\s*\S+', r'\1=[REDACTED]', s)
    return s

def save(name, obj):
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / name
    if p.exists():
        raise RuntimeError('Refusing overwrite: '+name)
    p.write_text(safe(json.dumps(obj, ensure_ascii=False, indent=2)), encoding='utf-8')
    print(safe(json.dumps(obj, ensure_ascii=False, indent=2)))

def local():
    records = []
    for name in ['transport_prior_attempts.json','transport_final.json','transport_final.stderr','transport_final.stdout','stage_preflight.json','stage_preflight.stderr','stage_preflight.stdout','return_status.json']:
        p = SOURCE / name
        b = p.read_bytes()
        records.append(dict(path=str(p.relative_to(ROOT)), bytes=len(b), sha256=hashlib.sha256(b).hexdigest(), mtime_utc=dt.datetime.fromtimestamp(p.stat().st_mtime, dt.timezone.utc).isoformat(), text=safe(b.decode('utf-8-sig'))))
    save('01_existing_logs.json', records)
    p = subprocess.run([SSH,'-G','-p',PORT,TARGET],capture_output=True,text=True,timeout=8)
    cfg = dict(line.split(' ',1) for line in p.stdout.splitlines() if ' ' in line)
    keep = ['batchmode','proxycommand','proxyjump','controlmaster','controlpath','controlpersist','identityagent','identitiesonly','preferredauthentications','requesttty','connecttimeout','connectionattempts','serveraliveinterval','serveralivecountmax','stricthostkeychecking','updatehostkeys']
    evidence = dict(utc=dt.datetime.now(dt.timezone.utc).isoformat(), client_version=subprocess.run([SSH,'-V'],capture_output=True,text=True,timeout=5).stderr.strip(), user_config_exists=(Path.home()/'.ssh/config').exists(), system_config_exists=Path('C:/ProgramData/ssh/ssh_config').exists(), effective_config={k:cfg.get(k,'NOT_LISTED') for k in keep}, hostname_matches=cfg.get('hostname')==HOST, user_matches=cfg.get('user')==USER, port_matches=cfg.get('port')==PORT, ssh_G_exit=p.returncode)
    save('02_local_client.json', evidence)

def history():
    result=[]
    sources=[('controller',Path.home()/'.codex/sessions/2026/07/29/rollout-2026-07-29T21-56-44-019fae29-d509-7622-93ed-00d8a1163e1c.jsonl'),('executor',Path.home()/'.codex/sessions/2026/08/26/rollout-2026-08-26T22-30-36-01a03e7a-e3f0-74a3-8091-640df910f5b5.jsonl')]
    for role,path in sources:
        for line in path.open(encoding='utf-8'):
            row=json.loads(line)
            if row.get('timestamp','') < '2026-09-10T06:30:00': continue
            payload=row.get('payload',{})
            if payload.get('type') not in ['function_call','custom_tool_call']: continue
            text=payload.get('arguments',payload.get('input',''))
            if not any(x in text for x in ['ssh','stage_preflight','transport_final']): continue
            if 'send_message_to_thread' in text: continue
            result.append(dict(role=role,timestamp=row.get('timestamp'),tool=payload.get('name'),call_id=payload.get('call_id'),arguments=safe(text)))
    save('03b_historical_invocations.json',result)

def probe():
    argv=[SSH,'-vvv','-p',PORT,'-o','BatchMode=yes','-o','ConnectTimeout=12','-o','ConnectionAttempts=1','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no',TARGET,'printf DIAG_REMOTE_OK']
    start=dt.datetime.now(dt.timezone.utc).isoformat(); tick=time.monotonic()
    try:
        p=subprocess.run(argv,capture_output=True,text=True,timeout=22)
        result=dict(exit=p.returncode,stdout=p.stdout,stderr=p.stderr)
    except subprocess.TimeoutExpired as e:
        result=dict(exit=None,timeout=True,stdout=(e.stdout or b'').decode(errors='replace'),stderr=(e.stderr or b'').decode(errors='replace'))
    result.update(utc_start=start,elapsed_seconds=round(time.monotonic()-tick,3),argv=argv,remote_operation='fixed printf only',RDS_reads=0,RDS_hashes=0)
    save('04_live_ssh_marker.json',result)

def stream():
    # In-memory synthetic upload/download plus explicitly bounded metadata reads.
    code=r'''
import os,json,socket,pathlib,subprocess,hashlib,time
root=pathlib.Path.home()/'coronary_Tcell/atlas'
assert socket.gethostname()=='staru06-server'
meta={'host_matches':True,'utc_epoch':time.time(),'load':os.getloadavg()}
meta['memory']={a.split(':')[0]:int(a.split()[1])*1024 for a in pathlib.Path('/proc/meminfo').read_text().splitlines() if a.startswith(('MemAvailable:','MemTotal:'))}
meta['paths']={}
for name in ['resume01_preflight','run05']:
 p=root/'results/HUMAN_CD8_BIOLOGY_01_v1'/name
 meta['paths'][name]={'exists':p.exists(),'is_dir':p.is_dir()}
 if p.is_dir():meta['paths'][name]['entries']=[{'name':q.name,'bytes':q.stat().st_size,'is_file':q.is_file()} for q in list(p.iterdir())[:30]]
meta['staged_script_names']=[p.name for p in (root/'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_run05_*')]
q=subprocess.run(['systemctl','show','ssh.service','--property=ActiveState,SubState,NRestarts,ExecMainStatus,ActiveEnterTimestamp'],capture_output=True,text=True,timeout=4)
meta['service']={'exit':q.returncode,'stdout':q.stdout,'stderr':q.stderr}
q=subprocess.run(['journalctl','-u','ssh.service','--since','2026-09-10 06:45:00 UTC','--until','2026-09-10 07:16:00 UTC','--no-pager','-n','100','-o','cat'],capture_output=True,text=True,timeout=4)
txt=q.stdout.lower()
meta['ssh_journal']={'exit':q.returncode,'entries_visible':q.stdout.strip() not in ('','-- No entries --'),'permission_limited':any(s in q.stderr.lower() for s in ['permission','not seeing messages','no journal files']),'pattern_counts':{s:txt.count(s) for s in ['maxstartups','drop connection','accepted publickey','connection closed','failed publickey','fatal:']}}
for p in ['/var/log/auth.log','/etc/ssh/sshd_config']:
 meta.setdefault('readable',{})[p]=os.access(p,os.R_OK)
print(json.dumps(meta),flush=True)
print('Z'*131072,flush=True)
'''
    code += '\n#' + 'U'*131072 + '\n'
    argv=[SSH,'-vv','-p',PORT,'-o','BatchMode=yes','-o','ConnectTimeout=12','-o','ServerAliveInterval=10','-o','ConnectionAttempts=1','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no',TARGET,'python3 -']
    start=dt.datetime.now(dt.timezone.utc).isoformat();tick=time.monotonic()
    try:
        p=subprocess.run(argv,input=code.encode(),capture_output=True,timeout=30)
        stdout=p.stdout; lines=stdout.splitlines()
        result=dict(exit=p.returncode,stdout_bytes=len(stdout),stdout_sha256=hashlib.sha256(stdout).hexdigest(),stderr=p.stderr.decode(errors='replace'),synthetic_download_exact=len(lines)==2 and lines[1]==b'Z'*131072)
        if lines:result['remote_metadata']=json.loads(lines[0])
    except subprocess.TimeoutExpired as e:
        result=dict(exit=None,timeout=True,partial_stdout_bytes=len(e.stdout or b''),stderr=(e.stderr or b'').decode(errors='replace'))
    result.update(utc_start=start,elapsed_seconds=round(time.monotonic()-tick,3),argv=argv,upload_bytes=len(code.encode()),remote_files_written=0,RDS_reads=0,RDS_hashes=0)
    save('05_live_stream_metadata.json',result)

def final_boundary():
    source=(ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_transport_v1.py').read_text(encoding='utf-8')
    tree=ast.parse(source)
    remote=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='REMOTE' for t in n.targets))
    code='root_value='+repr(remote)+'\n'+r'''
import pathlib,json,socket,time
root=pathlib.Path(root_value)
assert socket.gethostname()=='staru06-server'
assert root.is_dir(), 'Existing authorized root must exist'
print(json.dumps({'phase':'start','authorized_root_exists':True,'home_derived_root_matches':(pathlib.Path.home()/'coronary_Tcell/atlas').resolve()==root.resolve(),'preflight_exists':(root/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight').exists(),'run05_exists':(root/'results/HUMAN_CD8_BIOLOGY_01_v1/run05').exists(),'staged_script_names':[p.name for p in (root/'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_run05_*')]}),flush=True)
time.sleep(12)
print(json.dumps({'phase':'end','held_seconds':12}),flush=True)
'''
    argv=[SSH,'-vv','-p',PORT,'-o','BatchMode=yes','-o','ConnectTimeout=12','-o','ServerAliveInterval=10','-o','ConnectionAttempts=1','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no',TARGET,'python3 -']
    start=dt.datetime.now(dt.timezone.utc).isoformat();tick=time.monotonic()
    try:
        p=subprocess.run(argv,input=code.encode(),capture_output=True,timeout=30)
        result=dict(exit=p.returncode,stdout=p.stdout.decode(errors='replace'),stderr=p.stderr.decode(errors='replace'))
    except subprocess.TimeoutExpired as e:
        result=dict(exit=None,timeout=True,stdout=(e.stdout or b'').decode(errors='replace'),stderr=(e.stderr or b'').decode(errors='replace'))
    result.update(utc_start=start,elapsed_seconds=round(time.monotonic()-tick,3),argv=argv,remote_files_written=0,RDS_reads=0,RDS_hashes=0)
    save('06_live_final_boundary.json',result)

def local_os():
    cmd=r'''
$p=Get-ItemProperty 'HKCU:\Software\Microsoft\Windows\CurrentVersion\Internet Settings' -ErrorAction SilentlyContinue
$r=[pscustomobject]@{UTC=[DateTime]::UtcNow.ToString('o');SystemProxyEnabled=[bool]$p.ProxyEnable;AutoConfigPresent=[bool]$p.AutoConfigURL;HTTP_PROXY_present=[bool]$env:HTTP_PROXY;HTTPS_PROXY_present=[bool]$env:HTTPS_PROXY;ALL_PROXY_present=[bool]$env:ALL_PROXY;UpAdapters=@(Get-NetAdapter | Where-Object Status -eq Up | Select-Object Name,InterfaceDescription,Status);RelatedProcessNames=@(Get-Process ssh,scp,sftp,mihomo,clash*,*verge* -ErrorAction SilentlyContinue | Select-Object -ExpandProperty ProcessName)}
$r | ConvertTo-Json -Depth 4
'''
    p=subprocess.run(['powershell.exe','-NoProfile','-NonInteractive','-Command',cmd],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=12)
    save('07_local_network_surface.json',dict(exit=p.returncode,stdout=p.stdout,stderr=p.stderr,network_connections_initiated=0))

if __name__=='__main__':
    prior={'probe':'04_live_ssh_marker.json','stream':'05_live_stream_metadata.json','final_boundary':'06_live_final_boundary.json'}
    if sys.argv[1] in prior and (OUT/prior[sys.argv[1]]).exists():
        raise SystemExit('Probe already recorded; refusing another network attempt')
    {'local':local,'history':history,'probe':probe,'stream':stream,'final_boundary':final_boundary,'local_os':local_os}[sys.argv[1]]()
