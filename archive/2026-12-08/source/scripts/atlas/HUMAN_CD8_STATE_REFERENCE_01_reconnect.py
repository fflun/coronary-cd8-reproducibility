"""Read-only reconnect probe; no analysis or object reads."""
import datetime as dt
import hashlib
import json
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
OUT = RUN / 'logs/reconnect01'
OUT.mkdir(exist_ok=False)
task = ROOT / 'reports/tasks/HUMAN-CD8-STATE-REFERENCE-01_executor_task_v1.md'
assert hashlib.sha256(task.read_bytes()).hexdigest() == 'dade9a8effb955cf482ccbd08fed9b053ee866403c2ea71f41c3b660b8c5feb7'
probe = r'''
import os,json,socket,datetime,subprocess
from pathlib import Path
p=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01')
ps=subprocess.run(['ps','-u',str(os.getuid()),'-o','pid,etime,pcpu,rss,args'],capture_output=True,text=True)
rows=[s for s in ps.stdout.splitlines() if 'HUMAN_CD8_STATE_REFERENCE' in s and 'python3 -' not in s]
print(json.dumps({'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'hostname':socket.gethostname(),'uid':os.getuid(),'run_exists':p.exists(),'run_files':[str(x.relative_to(p)) for x in p.rglob('*') if x.is_file()] if p.exists() else [],'task_processes':rows,'object_reads':0,'analysis_started':False}))
'''
argv=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
start=time.monotonic()
receipt={'start_utc':dt.datetime.now(dt.timezone.utc).isoformat(),'argv':argv,'attempt':1,'max_attempts':3,'read_only':True}
with (OUT/'stdout.txt').open('xb') as stdout, (OUT/'ssh_protocol.log').open('xb') as stderr:
    try:
        r=subprocess.run(argv,input=probe.encode(),stdout=stdout,stderr=stderr,timeout=180)
        receipt['ssh_exit']=r.returncode
        receipt['timeout']=False
    except subprocess.TimeoutExpired:
        receipt['ssh_exit']=None
        receipt['timeout']=True
receipt['elapsed_seconds']=time.monotonic()-start
receipt['end_utc']=dt.datetime.now(dt.timezone.utc).isoformat()
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
print(json.dumps(receipt))
print((OUT/'stdout.txt').read_text(encoding='utf-8',errors='replace'))
