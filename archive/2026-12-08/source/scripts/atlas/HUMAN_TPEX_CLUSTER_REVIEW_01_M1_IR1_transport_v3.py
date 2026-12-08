"""Controller-authorized I0 connection-lifecycle revision; unchanged adapter_v2/reader."""
import base64,ast,json
import HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_transport as base
base.RUN=base.RUN/'interface_revision02';base.REMOTE=base.REMOTE+'/interface_revision02'
base.RUN.mkdir(exist_ok=True);(base.RUN/'logs').mkdir(exist_ok=True)
original=base.payload
def revised(phase,action):
 text=original(phase,action)
 if phase=='I0' and action=='launch':
  line,body=text.split('\n',1);config=ast.literal_eval(line.removeprefix('CONFIG='))
  for name,new in [('adapter.R','adapter_v2.R'),('preflight.R','preflight_v3.R')]:
   config['files'][name.replace('.R','_base.R')]=config['files'][name]
   p=base.ROOT/'scripts/atlas'/('HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_'+new)
   config['files'][name]=base64.b64encode(p.read_bytes()).decode()
  text='CONFIG='+repr(config)+'\n'+body
 if phase=='I1' and action=='launch':
  lock=json.loads((base.RUN.parent/'I0_production_implementation_lock.json').read_text(encoding='utf-8'))
  line,body=text.split('\n',1)
  guard='import hashlib,json\nfrom pathlib import Path\nlock='+repr(lock)+'\nroot=Path(CONFIG["root"])\n'
  guard+='for name,digest in lock["runtime_files"].items():\n assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest, "Runtime hash mismatch: "+name\n'
  guard+='lockfile=root/"I1_implementation_lock.json"\nif not lockfile.exists():\n with lockfile.open("x") as f:json.dump(lock,f,indent=2)\nelse:\n assert json.loads(lockfile.read_text())==lock\n'
  text=line+'\n'+guard+body
 return text
base.payload=revised
if __name__=='__main__':base.main()
