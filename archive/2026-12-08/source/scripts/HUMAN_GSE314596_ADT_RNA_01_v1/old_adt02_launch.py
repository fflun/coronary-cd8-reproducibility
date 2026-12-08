from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,os,json,datetime
base=Path(__file__).parent;run=Path('C:/Users/CYZ20/Documents/单细胞测序/results/HUMAN_CD8_ADT_CAI_02_v1')
rs='C:/Program Files/R/R-4.6.1/bin/Rscript.exe'
env=os.environ.copy();env['LC_ALL']='';env['LANG']=''
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:env[k]='1'
parse=subprocess.run([rs,'--vanilla','-e',"invisible(parse('adt02_patient.R'));cat('PARSE_PASS\\n')"],env=env,cwd=base,capture_output=True,text=True)
assert parse.returncode==0,parse.stderr
lock=run/'execution_started.json'
with lock.open('x',encoding='utf-8') as f:json.dump(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),pid=os.getpid(),workers=2,inner_threads=1,real_expression_read_starts_now=True),f)
def work(i):
 with (run/'logs'/f'patient_{i}.stdout.log').open('wb') as f:
  p=subprocess.run([rs,'--vanilla',str(base/'adt02_patient.R'),str(i)],env=env,stdout=f,stderr=subprocess.STDOUT,cwd=base)
 print('PATIENT_EXIT',i,p.returncode,flush=True)
 return dict(patient_index=i,exit=p.returncode)
with ThreadPoolExecutor(max_workers=2) as ex:results=list(ex.map(work,range(1,7)))
(run/'execution_exit.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
print('ALL_PATIENTS_DONE',results,flush=True)
