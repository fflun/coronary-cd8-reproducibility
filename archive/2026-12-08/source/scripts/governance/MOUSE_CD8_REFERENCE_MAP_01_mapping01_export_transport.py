from pathlib import Path
import json,base64,subprocess,ast
import MOUSE_CD8_REFERENCE_MAP_01_mapping01_transport as t
import MOUSE_CD8_REFERENCE_MAP_01_M0_fixed_reference_resume02_remote as m
def main():
 D=t.D;code=t.ROOT/'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_mapping01_export.R';payload=base64.b64encode(code.read_bytes()).decode()
 boot='''import pathlib,json,base64,subprocess,os,socket,hashlib,datetime
run=pathlib.Path(__RUN__)
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
assert json.loads((run/'logs/compute_result.json').read_text())['status']=='M1_M3_COMPLETE'
assert not (run/'logs/export_start.json').exists(),'EXISTING_EXPORT_CHECK_REQUIRED'
def emit(x):print(json.dumps(x),flush=True)
def save(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2)
before=set(str(p) for p in run.rglob('*') if p.is_file())
with (run/'code/export.R').open('xb') as f:f.write(base64.b64decode(__PAYLOAD__))
with (run/'logs/export_stdout.log').open('xb') as so,(run/'logs/export_stderr.log').open('xb') as se:
 p=subprocess.Popen(['/usr/bin/time','-v','/usr/local/bin/Rscript',str(run/'code/export.R'),str(run)],stdout=so,stderr=se,start_new_session=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
 save(run/'logs/export_start.json',{'pid':p.pid,'start':datetime.datetime.now(datetime.timezone.utc).isoformat()});emit({'event':'EXPORT_START','pid':p.pid})
 rc=p.wait()
save(run/'logs/export_exit.json',{'pid':p.pid,'exit_code':rc,'end':datetime.datetime.now(datetime.timezone.utc).isoformat()})
for f in sorted(run.rglob('*')):
 if f.is_file() and str(f) not in before and f.suffix!='.rds':
  b=f.read_bytes();emit({'event':'FILE','path':str(f.relative_to(run)),'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'data':base64.b64encode(b).decode()})
emit({'event':'EXPORT_EXIT','exit_code':rc});sys.exit(rc)
'''.replace('import pathlib,','import sys,pathlib,').replace('__RUN__',repr(t.REMOTE)).replace('__PAYLOAD__',repr(payload))
 ast.parse(boot);m.save(D/'export_script_freeze.json',t.row(code))
 with (D/'export_bootstrap.py').open('x',encoding='utf-8') as f:f.write(boot)
 cmd=['ssh','-p','8061','-o','BatchMode=yes','-o','ConnectTimeout=12','-o','ConnectionAttempts=1','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
 with (D/'export_ssh_stderr.log').open('xb') as se,(D/'export_ssh_stdout.log').open('xb') as so:
  p=subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=se);m.save(D/'export_ssh_start.json',{'pid':p.pid,'start':m.now(),'command':cmd});p.stdin.write(boot.encode());p.stdin.close()
  for line in p.stdout:
   so.write(line)
   try:x=json.loads(line)
   except ValueError:continue
   if x.get('event')=='FILE':
    rel=Path(x['path']);assert not rel.is_absolute() and '..' not in rel.parts
    b=base64.b64decode(x['data']);assert m.hashlib.sha256(b).hexdigest()==x['sha256'];dest=D/'remote'/rel;dest.parent.mkdir(parents=True,exist_ok=True)
    with dest.open('xb') as f:f.write(b)
   else:print(json.dumps(x),flush=True)
  rc=p.wait()
 m.save(D/'export_ssh_exit.json',{'pid':p.pid,'exit_code':rc,'end':m.now()})
if __name__=='__main__':main()
