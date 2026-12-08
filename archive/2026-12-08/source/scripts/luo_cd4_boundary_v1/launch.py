from remote import root, call, transport
import json,base64
from pathlib import Path
s=Path(__file__).with_name('contrast.R')
def enc(p): return base64.b64encode(p.read_bytes()).decode()
code=f"import base64\nfiles={{'contrast.R':{enc(s)!r},'candidate642.csv':{enc(root/'results/tables/LUO_CD4_BOUNDARY_v1/candidate642.csv')!r}}}\n"+"""
pre=json.loads((d/'preflight.json').read_text())
assert pre['status']=='PREFLIGHT_PASS' and not (d/'launch.json').exists()
for name,val in files.items(): (d/name).write_bytes(base64.b64decode(val))
env=os.environ.copy()
env.update(RETICULATE_PYTHON=json.loads((q/'config.json').read_text())['python'],NUMBA_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
import resource
def limit(): resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3))
job=subprocess.Popen(['/usr/local/bin/Rscript',str(d/'contrast.R'),str(d),str(q)],cwd=d,env=env,stdout=open(d/'compute.log','x'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL,preexec_fn=limit)
receipt=dict(pid=job.pid,task='only CD4 flag removed',memory_GiB=24,cores=4)
(d/'launch.json').write_text(json.dumps(receipt))
print(json.dumps(receipt))
"""
print(call('launch',code))
