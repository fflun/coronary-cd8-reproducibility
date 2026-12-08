import sys,json,os,subprocess,importlib.metadata
from pathlib import Path
root=Path(sys.argv[1]);out=Path.cwd();env=root/'environment';env.mkdir(exist_ok=True)
versions={p:importlib.metadata.version(p) for p in ['scanpy','anndata','numpy','scipy','igraph','scikit-misc','matplotlib']}
(env/'receipt.json').write_text(json.dumps(dict(status='ENVIRONMENT_SYNTHETIC_PASS',environment_reused=True,python=sys.executable,versions=versions,gate='actual chain below; export requires its PASS'),indent=2))
logic=root/'logic_preflight_v2';logic.mkdir(exist_ok=False)
cmd=[sys.executable,str(root/'code/analysis.py'),str(root)]
with (logic/'run.stdout').open('xb') as o,(logic/'run.stderr').open('xb') as e:p=subprocess.run(cmd,cwd=logic,stdout=o,stderr=e)
(logic/'exit.json').write_text(json.dumps(dict(exit=p.returncode)))
assert p.returncode==0,'Synthetic chain failed; no research data read'
(out/'receipt.json').write_text(json.dumps(dict(status='SYNTHETIC_PREFLIGHT_PASS',versions=versions)))
print('SYNTHETIC_PREFLIGHT_PASS',flush=True)
