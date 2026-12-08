"""Read-only controller audit. No scientific run, package installation, or RDS read."""
from pathlib import Path
import csv
import hashlib
import json
import subprocess
import datetime

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_review01'
assert OUT.is_dir() and not (OUT / 'integrity_summary.json').exists()

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()

def save(name, obj):
    with (OUT/name).open('x', encoding='utf-8', newline='\n') as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)
        f.write('\n')

records = []
run = ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1'
for x in json.loads((run/'run02/local_pre.json').read_text(encoding='utf-8')):
    for route, base in [('live_local',ROOT),('staged',run/'run02/inputs')]:
        p=base/x['path']
        records.append(dict(scope='49_snapshots_'+route,path=str(p.relative_to(ROOT)),
          expected=x['sha256'],observed=sha(p),match=sha(p)==x['sha256']))
for scope,filename in [('run04_outputs','output_manifest.json'),('run04_preserved','preservation_pre.json')]:
    for x in json.loads((run/'run04/logs'/filename).read_text(encoding='utf-8')):
        p=ROOT/x['path']
        records.append(dict(scope=scope,path=x['path'],expected=x['sha256'],observed=sha(p),
          match=sha(p)==x['sha256'] and p.stat().st_size==x['bytes']))
save('local_integrity_records.json',records)
remote = r'''
import json,subprocess,os,pathlib,socket,datetime
result={'host':socket.gethostname(),'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'scientific_analysis_started':False,'RDS_read':False}
assert result['host']=='staru06-server'
expr='p<-c("data.table","jsonlite","digest","SeuratObject","ggplot2");cat(R.version.string,"\n");cat(paste(.libPaths(),collapse="|"),"\n");for(n in p)cat(n,requireNamespace(n,quietly=TRUE),"\n")'
for name,args in [('default',[]),('vanilla',['--vanilla'])]:
 r=subprocess.run(['Rscript']+args+['-e',expr],capture_output=True,text=True,timeout=25)
 result[name]={'argv':['Rscript']+args+['-e','ALLOWLIST_DEPENDENCY_PROBE_ONLY'],'exit':r.returncode,'stdout':r.stdout,'stderr':r.stderr}
active=[]
for p in pathlib.Path('/proc').glob('[0-9]*/cmdline'):
 try:
  if p.stat().st_uid!=os.getuid():continue
  parts=p.read_bytes().split(b'\0')
  if any(b'HUMAN_CD8_BIOLOGY_01_executor_run' in a and a.endswith(b'.R') for a in parts):active.append(p.parent.name)
 except (OSError,PermissionError):pass
result['matching_analysis_processes']=active
result['run05_exists']=(pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_BIOLOGY_01_v1/run05')).exists()
print(json.dumps(result))
'''
r=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-p','8061','t130627@biotrainee.cn','python3 -'],input=remote,capture_output=True,text=True,timeout=60)
save('remote_probe_receipt.json',dict(returncode=r.returncode,stderr=r.stderr,
     observation=json.loads(r.stdout) if r.returncode==0 else None,failed_stdout=r.stdout if r.returncode else None))
summary=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),all_local_hashes_match=all(x['match'] for x in records),
 counts={k:sum(x['scope']==k for x in records) for k in sorted(set(x['scope'] for x in records))},
 STATUS_sha256=sha(ROOT/'STATUS.md'),
 taskbook_sha256=sha(ROOT/'reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md'),
 script_sha256=sha(ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R'),
 read_only_remote_probe_exit=r.returncode,RDS_deserialized=False,scientific_executor_launched=False)
save('integrity_summary.json',summary)
print(json.dumps(summary,ensure_ascii=False,indent=2))
if r.returncode==0:print(r.stdout)
