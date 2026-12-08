"""Resume hash verification only; one retry of failed publisher request, no redownload."""
import sys,json,subprocess,hashlib,urllib.request,time,zipfile,email,ast
from pathlib import Path
ROOT=Path(sys.argv[1]);OUT=Path.cwd();OLD=ROOT/'environment';W=ROOT/'wheelhouse';py=str(ROOT/'private_env/bin/python')
assert json.loads((OLD/'exit.json').read_text())['exit']==1
assert 'TimeoutError: The read operation timed out' in (OLD/'run.stderr').read_text()
manifest=json.loads((OLD/'wheel_manifest.json').read_text());done={x['file'] for x in manifest}
remaining=[p for p in sorted(W.glob('*.whl')) if p.name not in done]
elapsed=time.time()-json.loads((OLD/'exit.json').read_text())['time']
if elapsed<60:time.sleep(60-elapsed)
for i,p in enumerate(remaining):
 with zipfile.ZipFile(p) as z:meta=email.message_from_bytes(z.read(next(n for n in z.namelist() if n.endswith('.dist-info/METADATA'))))
 name,version=meta['Name'],meta['Version'];url=f'https://pypi.org/pypi/{name}/{version}/json'
 attempts=[2] if i==0 else [1,2]
 for attempt in attempts:
  start=time.time()
  try:
   with urllib.request.urlopen(url,timeout=45) as r:info=json.load(r)
   record=dict(file=p.name,url=url,attempt=attempt,start=start,end=time.time(),status='OK')
  except Exception as e:
   record=dict(file=p.name,url=url,attempt=attempt,start=start,end=time.time(),status='ERROR',error=type(e).__name__+': '+str(e))
   with (OUT/'verification_requests.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
   if attempt==2:
    (ROOT/'CONNECTION_STOP.json').write_text(json.dumps(record,indent=2));raise
   time.sleep(60);continue
  with (OUT/'verification_requests.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
  break
 entry=next(x for x in info['urls'] if x['filename']==p.name)
 actual=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();assert actual==entry['digests']['sha256']
 manifest.append(dict(file=p.name,name=name,version=version,bytes=p.stat().st_size,sha256=actual,publisher_url=entry['url'],verified=True))
 (OUT/'wheel_manifest.json').write_text(json.dumps(manifest,indent=2));print('VERIFIED',p.name,flush=True)
def run(cmd,name):
 with (OUT/(name+'.stdout')).open('xb') as o,(OUT/(name+'.stderr')).open('xb') as e:p=subprocess.run(cmd,stdout=o,stderr=e,timeout=900)
 (OUT/(name+'.exit.json')).write_text(json.dumps(dict(command=cmd,exit=p.returncode,time=time.time())))
 if p.returncode:raise RuntimeError(name+' failed; inspect')
pins=['scanpy==1.11.5','numpy==2.2.6','igraph==0.11.9','statsmodels==0.14.5','scikit-misc==0.5.2']
run([py,'-m','pip','install','--no-index','--find-links',str(W),*pins],'install');run([py,'-m','pip','check'],'pip_check')
tree=ast.parse((OLD/'HUMAN_CD8_PAGA_DPT_environment.py').read_text())
test=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='test' for t in n.targets))
(OUT/'synthetic_test.py').write_text(test);run([py,str(OUT/'synthetic_test.py')],'synthetic')
receipt=json.loads((OUT/'receipt.json').read_text());receipt['environment_resume']=str(OUT);receipt['all_wheels_publisher_sha_verified']=len(manifest);receipt['initial_verification_timeout_preserved']=True
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2))
assert not (OLD/'receipt.json').exists();(OLD/'receipt.json').write_text(json.dumps(receipt,indent=2))
print('ENVIRONMENT SYNTHETIC PASS',flush=True)
