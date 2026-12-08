"""Read-only connection investigation. Explicit CLI attempts, maximum two."""
from pathlib import Path
import collections, datetime as dt, hashlib, json, re, subprocess, sys, time

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/diagnostics/2026-09-12_connection01'
known=json.loads((ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight/transport_final.json').read_text(encoding='utf-8-sig'))['argv']
target=known[-2]; user,host=target.split('@'); port=known[known.index('-p')+1]

def safe(s):
    for a,b in [(target,'[EXISTING_TARGET]'),(host,'[HOST]'),(user,'[REMOTE_USER]'),('CYZ20','[LOCAL_USER]')]:s=s.replace(a,b)
    s=re.sub(r'(?<!\d)'+re.escape(port)+r'(?!\d)','[PORT]',s)
    s=re.sub(r'\b(?:\d{1,3}\.){3}\d{1,3}\b','[IP]',s)
    return re.sub(r'SHA256:[A-Za-z0-9+/=]+','SHA256:[FINGERPRINT]',s)

def save(path,obj):
    with path.open('x',encoding='utf-8') as f:f.write(safe(json.dumps(obj,ensure_ascii=False,indent=2)))

def history():
    OUT.mkdir(parents=True,exist_ok=False)
    rows=[]
    for label,base,names in [
        ('mouse_current',ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/logs/env01',['attempt1','attempt2']),
        ('human_previous',ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/logs',['ssh01','ssh02','ssh03'])]:
        for name in names:
            directory=base/name
            receipt=json.loads((directory/'receipt.json').read_text(encoding='utf-8-sig'))
            protocol=directory/('stderr.log' if label=='mouse_current' else 'ssh_protocol.log')
            txt=protocol.read_text(encoding='utf-8',errors='replace')
            rows.append(dict(group=label,attempt=name,receipt={k:v for k,v in receipt.items() if k in ['start','end','exit_code','ssh_exit','elapsed','stage','timeout']},source=protocol.relative_to(ROOT).as_posix(),source_sha256=hashlib.sha256(protocol.read_bytes()).hexdigest(),phase_lines=[{'line':i,'text':safe(x)} for i,x in enumerate(txt.splitlines(),1) if any(z in x for z in ['Connection established.','Exceeded MaxStartups','Connection closed by remote host','Authenticated to ','exec request accepted','Exit status'])]))
    save(OUT/'history.json',rows)
    print(json.dumps(rows,ensure_ascii=False,indent=2))

REMOTE=r'''
import collections,datetime,json,os,pathlib,re,socket,subprocess,time
assert socket.gethostname()=='staru06-server','UNEXPECTED_HOST'
result={'hostname':'staru06-server','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'affinity_cpus':len(os.sched_getaffinity(0)),'loadavg':os.getloadavg(),'memory':{x.split(':')[0]:int(x.split()[1])*1024 for x in pathlib.Path('/proc/meminfo').read_text().splitlines() if x.startswith(('MemAvailable:','MemTotal:'))}}
def run(cmd):
 try:
  p=subprocess.run(cmd,capture_output=True,text=True,timeout=4)
  return p.returncode,p.stdout,p.stderr
 except subprocess.TimeoutExpired:return None,'','TIMEOUT'
rc,stdout,stderr=run(['systemctl','show','ssh.service','--property=ActiveState,SubState,NRestarts,ExecMainStatus,ActiveEnterTimestamp'])
result['service']={'exit':rc,'fields':stdout.strip().splitlines(),'stderr_present':bool(stderr)}
files=[pathlib.Path('/etc/ssh/sshd_config')]+sorted(pathlib.Path('/etc/ssh/sshd_config.d').glob('*.conf'))[:10]
configs=[]
for f in files:
 try:
  text=f.read_text()[:65536];directives=[]
  for i,line in enumerate(text.splitlines(),1):
   m=re.match(r'\s*(#\s*)?(MaxStartups|PerSourceMaxStartups|LoginGraceTime|MaxSessions)\s+([0-9a-zA-Z:]+)\s*(?:#.*)?$',line,re.I)
   if m:directives.append({'line':i,'commented':bool(m[1]),'key':m[2],'value':m[3]})
  configs.append({'file':f.name,'readable':True,'directives':directives,'has_match':bool(re.search(r'^\s*Match\s',text,re.M)),'has_include':bool(re.search(r'^\s*Include\s',text,re.M))})
 except OSError:configs.append({'file':f.name,'readable':False})
result['static_config_not_effective_config']=configs
rc,stdout,stderr=run(['ps','-eo','comm='])
result['sshd_named_processes']={'query_exit':rc,'count':sum(x.strip()=='sshd' for x in stdout.splitlines())}
connection=os.environ.get('SSH_CONNECTION','').split()
if len(connection)==4 and connection[-1].isdigit():
 rc,stdout,stderr=run(['ss','-Htan','sport = :'+connection[-1]])
 result['server_ssh_port_tcp_states']={'exit':rc,'counts':dict(collections.Counter(x.split()[0] for x in stdout.splitlines() if x.split())),'includes_this_probe':True}
rc,stdout,stderr=run(['journalctl','-u','ssh.service','--since','15 minutes ago','-n','200','--no-pager','-o','cat'])
result['journal']={'exit':rc,'any_visible_entries':stdout.strip() not in ('','-- No entries --'),'permission_hint':any(x in stderr.lower() for x in ['permission','not seeing messages']),'maxstartups_lines':sum('maxstartups' in x.lower() for x in stdout.splitlines()),'limit':200}
result['auth_log_readable']=os.access('/var/log/auth.log',os.R_OK)
result['RDS_reads']=0;result['RDS_hashes']=0;result['remote_files_written']=0
print(json.dumps(result))
'''

def probe(n):
    assert n in (1,2)
    d=OUT/f'probe{n}'
    assert OUT.exists() and not d.exists(),'Refuse duplicate probe'
    if n==2:
        first=json.loads((OUT/'probe1/receipt.json').read_text())
        assert first['exit_code'] in (255,None) and not first['hard_conflict']
        assert (dt.datetime.now(dt.timezone.utc)-dt.datetime.fromisoformat(first['end_utc'])).total_seconds()>=60
    d.mkdir()
    cmd=[r'C:\WINDOWS\System32\OpenSSH\ssh.exe','-vv','-p',port,'-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no',target,'python3 -']
    start=dt.datetime.now(dt.timezone.utc);tick=time.monotonic()
    save(d/'started.json',{'start_utc':start.isoformat(),'argv':cmd,'outer_timeout_seconds':30,'requested_attempt':n,'single_worker':True})
    try:
        p=subprocess.run(cmd,input=REMOTE.encode(),capture_output=True,timeout=30)
        stdout,stderr,rc,timeout=p.stdout,p.stderr,p.returncode,False
    except subprocess.TimeoutExpired as e:stdout,stderr,rc,timeout=e.stdout or b'',e.stderr or b'',None,True
    end=dt.datetime.now(dt.timezone.utc);elapsed=time.monotonic()-tick
    text=stderr.decode(errors='replace')
    (d/'stdout.log').write_text(safe(stdout.decode(errors='replace')),encoding='utf-8')
    (d/'stderr.log').write_text(safe(text),encoding='utf-8')
    hard=any(x in text for x in ['REMOTE HOST IDENTIFICATION HAS CHANGED','Host key verification failed','Permission denied']) or b'UNEXPECTED_HOST' in stderr
    rec={'start_utc':start.isoformat(),'end_utc':end.isoformat(),'elapsed_seconds':round(elapsed,3),'exit_code':rc,'timeout':timeout,'hard_conflict':hard,'tcp_established':'Connection established.' in text,'authenticated':'Authenticated to ' in text,'maxstartups':'Exceeded MaxStartups' in text,'exec_accepted':'exec request accepted' in text,'remote_metadata_received':False,'RDS_reads':0,'RDS_hashes':0}
    if rc==0:
        metadata=json.loads(stdout);save(d/'server_status.json',metadata);rec['remote_metadata_received']=True
    save(d/'receipt.json',rec)
    print(json.dumps(rec,indent=2))
    if rc==0:print(safe(json.dumps(metadata,indent=2)))

if __name__=='__main__':
    if sys.argv[1]=='history':history()
    elif sys.argv[1] in ('1','2'):probe(int(sys.argv[1]))
