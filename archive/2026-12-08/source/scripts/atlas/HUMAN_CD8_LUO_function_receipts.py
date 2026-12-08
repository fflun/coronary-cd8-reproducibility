import sys,json,base64,tarfile,io,hashlib
from pathlib import Path
from HUMAN_CD8_LUO_function_transport import RUN,REMOTE,request
action,label=sys.argv[1:3]
payload='ACTION='+repr(action)+'\nREMOTE='+repr(REMOTE)+'\n'+r'''
import json,socket,subprocess,os,tarfile,io,base64,hashlib
from pathlib import Path
assert socket.gethostname()=='staru06-server';r=Path(REMOTE)
names=['environment_exit.json','environment_receipt.json','preflight_exit.json','preflight.json','launch.json','model_pid.json','exit.json','numeric_complete.json','compute_stdout.log','compute_stderr.log','environment_stdout.log','environment_stderr.log','preflight_stdout.log','preflight_stderr.log']
info={n:(r/n).read_text(errors='replace')[-6000:] for n in names if (r/n).exists()}
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,lstart=,args='],text=True)
info['processes']=[x for x in ps.splitlines() if 'LUO_TARGET_FUNCTION' in x]
if ACTION=='collect':
 assert (r/'exit.json').exists(),'science not complete'
 fs=[p for p in r.iterdir() if p.is_file() and p.suffix in ['.csv','.json','.log','.txt','.R','.py']]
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
print(json.dumps({k:(v[-1800:] if k.endswith('.log') else v) for k,v in data.items() if k!='manifest' and (not k.startswith('environment_') or k=='environment_exit.json')},ensure_ascii=False))
