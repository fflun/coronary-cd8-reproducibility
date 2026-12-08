"""Use existing bounded SSH transport, isolated run and no duplicate phases."""
import sys,json,base64
from pathlib import Path
import HUMAN_GSE253903_feasibility_transport as t
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1'
t.RUN=RUN;t.REMOTE=REMOTE
if __name__=='__main__':
 a=sys.argv[1:]
 if a[0]=='stage':
  files=[(p,'inputs/'+p.relative_to(RUN/'inputs').as_posix()) for p in (RUN/'inputs').rglob('*') if p.is_file()]+[(RUN/'design_freeze.json','design_freeze.json'),(ROOT/'scripts/atlas/HUMAN_GSE246315_FROZEN41_run.R','code/HUMAN_GSE246315_FROZEN41_run.R')]
  rows=[dict(path=n,data=base64.b64encode(p.read_bytes()).decode(),sha256=t.sha(p)) for p,n in files]
  payload='rootpath='+repr(REMOTE)+'\nrows='+repr(rows)+'\n'+'''import os,json,base64,hashlib
from pathlib import Path
root=Path(rootpath);assert not root.exists(),'Existing run: inspect, do not overwrite'
avail=int([x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')][0]);assert avail>4*1024*1024
assert os.getloadavg()[0]<os.cpu_count(),'Server busy: do not launch'
root.mkdir(parents=True);out=[]
for x in rows:
 p=root/x['path'];p.parent.mkdir(parents=True,exist_ok=True);b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p.write_bytes(b);out.append(dict(path=x['path'],bytes=len(b),sha256=x['sha256']))
print(json.dumps(dict(staged=out,load=os.getloadavg(),CPU=os.cpu_count(),memory_available_KiB=avail)))
'''
  r=t.request('ssh01_stage',payload);(RUN/'staging_receipt.json').write_text(r);o=json.loads(r);print(json.dumps({k:(len(v) if k=='staged' else v) for k,v in o.items()}))
 elif a[0]=='repair_code':
  p=ROOT/'scripts/atlas/HUMAN_GSE246315_FROZEN41_run.R'
  payload='rootpath='+repr(REMOTE)+'\ndata='+repr(base64.b64encode(p.read_bytes()).decode())+'\nexpected='+repr(t.sha(p))+'\n'+'''import json,hashlib,base64
from pathlib import Path
r=Path(rootpath);assert not (r/'analysis').exists();p=r/'code/HUMAN_GSE246315_FROZEN41_run.R';old=p.with_suffix('.R.before_parse_fix');assert not old.exists();p.rename(old);b=base64.b64decode(data);assert hashlib.sha256(b).hexdigest()==expected;p.write_bytes(b)
print(json.dumps(dict(reason='extra closing parenthesis fixed before scientific execution; failed environment preserved',old_sha256=hashlib.sha256(old.read_bytes()).hexdigest(),new_sha256=expected,parameters_changed=False)))
'''
  z=t.request('ssh04_parse_repair',payload);(RUN/'parse_repair_receipt.json').write_text(z);print(z)
 elif a[0]=='phase':t.phase(a[1],'scripts/atlas/HUMAN_GSE246315_FROZEN41_run.R','/usr/local/bin/Rscript',a[2])
 elif a[0]=='status':t.status(a[1],a[2],len(a)>3 and a[3]=='collect')
 elif a[0]=='final':t.final_process_check()
