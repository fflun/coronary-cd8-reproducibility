import sys,json,base64,tarfile,io,hashlib
from pathlib import Path
from HUMAN_CD8_LUO_transport import RUN,request
action,label=sys.argv[1:3]
payload='ACTION='+repr(action)+'\n'+r'''
import json,socket,subprocess,os,tarfile,io,base64,hashlib
from pathlib import Path
assert socket.gethostname()=='staru06-server'
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01')
info={n:(r/n).read_text() for n in ['launch.json','model_pid.json','exit.json','numeric_complete.json','compute_stdout.log','compute_stderr.log','supervisor_stderr.log'] if (r/n).exists()}
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,lstart=,args='],text=True)
info['processes']=[x for x in ps.splitlines() if 'HUMAN_CD8_LUO' in x]
if ACTION=='collect':
 assert (r/'exit.json').exists(),'not complete'
 fs=[p for p in r.iterdir() if p.is_file()]
 info['manifest']=[dict(name=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in fs]
 b=io.BytesIO()
 with tarfile.open(fileobj=b,mode='w:gz') as t:
  for p in fs:t.add(p,arcname=p.name)
 info['archive']=base64.b64encode(b.getvalue()).decode()
print(json.dumps(info))
'''
out=request(label,payload,120);data=json.loads(out)
if 'archive' in data:
 b=base64.b64decode(data.pop('archive'));dest=RUN/'remote';dest.mkdir(exist_ok=True)
 with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as tar:
  for ent in tar.getmembers():
   assert ent.isfile() and Path(ent.name).name==ent.name
   bb=tar.extractfile(ent).read();p=dest/ent.name
   if p.exists():assert p.read_bytes()==bb,'Existing delivery differs'
   else:p.write_bytes(bb)
 for m in data['manifest']:
  b=(dest/m['name']).read_bytes();assert len(b)==m['bytes'] and hashlib.sha256(b).hexdigest()==m['sha256']
(RUN/(label+'_result.json')).write_text(json.dumps(data,indent=2))
print(json.dumps({k:v for k,v in data.items() if k!='manifest'},ensure_ascii=False))
