from pathlib import Path
import json,urllib.request,hashlib,sys,subprocess,importlib.metadata as im,concurrent.futures,time
from packaging.requirements import Requirement
R=Path(__file__).resolve().parents[2];O=R/'results/LUO_SINGLE_COHORT_v1/run01';src=json.loads((O/'local_dependency_sources.json').read_text());cache=O/'wheels';target=O/'local_site';cache.mkdir(exist_ok=True);target.mkdir(exist_ok=True)
versions={z['package'].lower().replace('_','-'):z['version'] for z in src}
# Resolve active transitive requirements before installing anything.
for z in src:
 for line in z['requires_dist'] or []:
  r=Requirement(line)
  if r.marker and not r.marker.evaluate({'extra':''}):continue
  key=r.name.lower().replace('_','-')
  if key in versions:continue
  try:im.version(r.name)
  except im.PackageNotFoundError:
   with urllib.request.urlopen('https://pypi.org/pypi/'+r.name+'/json',timeout=20) as response:a=json.load(response)
   fs=[f for f in a['urls'] if f['filename'].endswith(('cp312-cp312-win_amd64.whl','py3-none-any.whl'))];assert len(fs)==1,r.name
   assert a['info']['version'] in r.specifier
   src.append(dict(package=r.name,version=a['info']['version'],requires_dist=a['info']['requires_dist'],file=fs[0]));versions[key]=a['info']['version']
(O/'local_dependency_sources_resolved.json').write_text(json.dumps(src,indent=2))
for z in src:
 for line in z['requires_dist'] or []:
  r=Requirement(line)
  if r.marker and not r.marker.evaluate({'extra':''}):continue
  v=versions.get(r.name.lower().replace('_','-')) or im.version(r.name)
  assert v in r.specifier,(line,v)
def get(z):
 f=z['file'];p=cache/f['filename'];start=time.time()
 if not p.exists():
  with urllib.request.urlopen(f['url'],timeout=40) as response:p.write_bytes(response.read())
 assert p.stat().st_size==f['size'] and hashlib.sha256(p.read_bytes()).hexdigest()==f['digests']['sha256'],p
 return str(p)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:paths=list(ex.map(get,src))
cmd=[sys.executable,'-m','pip','install','--no-index','--no-deps','--target',str(target),*paths]
p=subprocess.run(cmd,capture_output=True);(O/'local_install_stdout.log').write_bytes(p.stdout);(O/'local_install_stderr.log').write_bytes(p.stderr);assert p.returncode==0,p.stderr.decode(errors='replace')
sys.path.insert(0,str(target));import scipy,sklearn,joblib,threadpoolctl,numpy as np
from scipy.spatial import cKDTree
from sklearn.metrics import adjusted_rand_score
assert adjusted_rand_score([0,0,1],[1,1,0])==1 and cKDTree(np.eye(3)).query(np.eye(3),k=1)[0].sum()==0
z=dict(status='PASS',python=sys.version,private_site=str(target),versions={n:im.version(n) for n in ['numpy','scipy','scikit-learn','joblib','threadpoolctl']},official_wheel_hashes_verified=True,dependency_closure_checked=True,synthetic_only=True,shared_environment_changed=False)
(O/'local_environment.json').write_text(json.dumps(z,indent=2));print(json.dumps(z,indent=2))
