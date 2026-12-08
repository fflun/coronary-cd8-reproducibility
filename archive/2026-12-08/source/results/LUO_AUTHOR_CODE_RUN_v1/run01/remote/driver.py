from pathlib import Path
import sys,json,subprocess,hashlib
r=Path(sys.argv[1]);pre=json.loads((r/'preflight.json').read_text())
assert pre['status']=='PREFLIGHT_PASS'
for name,h in pre['code_hashes'].items():assert hashlib.sha256((r/name).read_bytes()).hexdigest()==h
assert not (r/'science_started.json').exists()
subprocess.run(['/usr/local/bin/Rscript','pipeline.R','compute',str(r)],cwd=r,check=True)
subprocess.run([sys.executable,'analysis.py',str(r)],cwd=r,check=True)
