from pathlib import Path
import json,os,shutil,subprocess,time
p=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run01')
files=[]
if p.exists():
 for f in p.rglob('*'):
  if len(files)>500:break
  if f.is_file():files.append(dict(path=str(f.relative_to(p)),bytes=f.stat().st_size))
r=dict(time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),task_exists=p.exists(),files=files,disk=shutil.disk_usage(p if p.exists() else p.parent.parent)._asdict())
q=subprocess.run(['quota','-s'],capture_output=True,text=True,timeout=8)
r['quota']=dict(exit=q.returncode,stdout=q.stdout,stderr=q.stderr)
print(json.dumps(r))
