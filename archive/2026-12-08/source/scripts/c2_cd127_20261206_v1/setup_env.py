from pathlib import Path
import sys, subprocess, urllib.request, json, hashlib, datetime, venv
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/C2_CD127_STATE_SPECIFICITY_20261206_v1/run01'
RUN.mkdir(parents=True,exist_ok=True)
for n in ['logs','wheels','source_snapshot']: (RUN/n).mkdir(exist_ok=True)
events=[]
try:
 for name,version in [('scipy','1.16.3'),('statsmodels','0.14.6'),('patsy','1.0.2')]:
  start=datetime.datetime.now(datetime.timezone.utc).isoformat()
  url=f'https://pypi.org/pypi/{name}/{version}/json'
  with urllib.request.urlopen(url,timeout=30) as f: meta=json.load(f)
  (RUN/'source_snapshot'/f'{name}_{version}_pypi.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
  choices=[x for x in meta['urls'] if x['filename'].endswith('.whl') and (('cp312' in x['filename'] and 'win_amd64' in x['filename']) or 'py2.py3-none-any' in x['filename'] or 'py3-none-any' in x['filename'])]
  assert len(choices)==1,(name,[x['filename'] for x in choices])
  item=choices[0]; p=RUN/'wheels'/item['filename']
  if not p.exists():
   with urllib.request.urlopen(item['url'],timeout=45) as response, p.open('wb') as out:
    while chunk:=response.read(1024*1024): out.write(chunk)
  actual=hashlib.sha256(p.read_bytes()).hexdigest()
  assert actual==item['digests']['sha256']
  events.append(dict(package=name,version=version,url=item['url'],sha256=actual,bytes=p.stat().st_size,start=start,end=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='PASS'))
 env=RUN/'.venv'
 if not (env/'Scripts/python.exe').exists(): venv.EnvBuilder(with_pip=True,system_site_packages=True).create(env)
 py=env/'Scripts/python.exe'
 cmd=[str(py),'-m','pip','install','--no-index','--find-links',str(RUN/'wheels'),'scipy==1.16.3','statsmodels==0.14.6','patsy==1.0.2']
 r=subprocess.run(cmd,text=True,capture_output=True)
 (RUN/'logs/install.log').write_text(r.stdout+'\n'+r.stderr,encoding='utf-8')
 assert r.returncode==0,r.stderr
 check=subprocess.run([str(py),'-m','pip','check'],text=True,capture_output=True)
 (RUN/'logs/pip_check.log').write_text(check.stdout+check.stderr,encoding='utf-8')
 print('PRIVATE_ENV_READY',py, 'pip_check',check.returncode)
finally:
 (RUN/'dependency_download_receipt.json').write_text(json.dumps(events,indent=2),encoding='utf-8')
