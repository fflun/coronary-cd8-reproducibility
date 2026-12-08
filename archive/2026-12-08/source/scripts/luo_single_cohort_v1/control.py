from pathlib import Path
import sys,json,hashlib,base64,gzip,datetime
R=Path(__file__).resolve().parents[2];O=R/'results/LUO_SINGLE_COHORT_v1/run01'
sys.path.insert(0,str(R/'scripts/luo_author_code_v1'));import transport
transport.RUN=O
BASE='/home/data/t130627/coronary_Tcell/atlas';DEST=BASE+'/results/LUO_SINGLE_COHORT_v1/run01'
HEADER=f"from pathlib import Path\nimport os,json,subprocess,hashlib,shutil,base64,gzip\nb=Path({BASE!r});d=Path({DEST!r});p=b/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01'\n"
def call(label,code,timeout=120):return json.loads(transport.request(label,HEADER+code,timeout))
def main():
 mode=sys.argv[1];stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
 if mode=='inspect':
  z=call('inspect_'+stamp,"""
mem={x.split(':')[0]:int(x.split()[1]) for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith(('MemTotal:','MemAvailable:'))}
print(json.dumps(dict(existing_run=d.exists(),load=os.getloadavg(),cpu=os.cpu_count(),memory_kB=mem,files={str(f):dict(exists=f.exists(),size=f.stat().st_size if f.exists() else None) for f in [p/'task_library',b/'results/LUO_TNK_PARENT_v1/run01/context.rds',b/'results/LUO_CD8_ENTRY_REFIT_v1/run01/independent_cd8.rds']})))
""");(O/'inspection.json').write_text(json.dumps(z,indent=2));print(json.dumps(z,indent=2))
 elif mode=='launch':
  assert not (O/'launch.json').exists()
  names=['config.json','membership.csv','fixed_cd8.csv','sample_identity.csv','marker_contract.csv','verified_methods.R','authorization.json'];files={n:base64.b64encode((O/n).read_bytes()).decode() for n in names}
  files.update({n:base64.b64encode((Path(__file__).parent/n).read_bytes()).decode() for n in ['runner.R','worker.py']})
  z=call('launch_'+stamp,f'files={files!r}\n'+"""
assert not d.exists(), 'run already exists; inspect before any action'
avail=int(next(x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')).split()[1])*1024
assert avail>55*1024**3 and len(os.sched_getaffinity(0))>=8 and os.getloadavg()[0]<os.cpu_count()-8, 'resource budget unavailable'
d.mkdir(parents=True)
for n,v in files.items():(d/n).write_bytes(base64.b64decode(v))
(d/'task_library').symlink_to(p/'task_library',target_is_directory=True)
env=os.environ.copy();env['RETICULATE_PYTHON']=json.loads((b/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python'];env['R_LIBS_USER']='/home/data/t130627/R_libs'
j=subprocess.Popen(['python3','worker.py'],cwd=d,env=env,stdout=open(d/'worker.log','x'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL)
r=dict(pid=j.pid,stage='synthetic preflight then cohort subset then two parallel arms per layer',directory=str(d));(d/'launch.json').write_text(json.dumps(r));print(json.dumps(r))
""");(O/'launch.json').write_text(json.dumps(z,indent=2));print(z)
 elif mode=='status':
  z=call('status_'+stamp,"""
out={}
for f in d.glob('*_exit.json'):out[f.name]=json.loads(f.read_text())
for n in ['preflight.json','extract_done.json','worker_finished.json','TNK_human_done.json','TNK_mouse_done.json','CD8_human_done.json','CD8_mouse_done.json']:
 if (d/n).exists():out[n]=json.loads((d/n).read_text())
for f in d.glob('*.log'):out[f.name]=f.read_text(errors='replace')[-1200:]
print(json.dumps(out))
""");(O/('status_'+stamp+'.json')).write_text(json.dumps(z,indent=2));print(json.dumps({k:({a:v[a] for a in ['status','cells','clusters'] if a in v} if k.endswith('_done.json') else v[-260:] if k.endswith('.log') else v) for k,v in z.items() if k!='preflight.json'},indent=2))
 elif mode=='collect':
  z=call('collect_'+stamp,"""
assert (d/'worker_finished.json').exists(), 'not complete'
src=b/'results/LUO_TNK_PARENT_v1/run01/context.rds'
expected=json.loads((d/'config.json').read_text())['parent_sha']
actual=hashlib.sha256(src.read_bytes()).hexdigest();assert actual==expected,'parent changed during fits'
(d/'final_parent_check.json').write_text(json.dumps(dict(expected=expected,actual=actual,unchanged=True)))
out={}
for f in d.iterdir():
 if f.is_file() and not f.name.startswith('SYN_') and f.suffix not in ['.rds','.log']:
  v=f.read_bytes();out[f.name]=dict(sha256=hashlib.sha256(v).hexdigest(),data=base64.b64encode(gzip.compress(v,3)).decode())
print(json.dumps(out))
""",180)
  e=O/'exports';e.mkdir(exist_ok=True)
  for n,v in z.items():
   x=gzip.decompress(base64.b64decode(v['data']));assert hashlib.sha256(x).hexdigest()==v['sha256'];(e/n).write_bytes(x)
  (O/('collection_'+stamp+'.json')).write_text(json.dumps({n:v['sha256'] for n,v in z.items()},indent=2));print('collected',len(z),'files')
if __name__=='__main__':main()
