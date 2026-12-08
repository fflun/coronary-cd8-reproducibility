from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,os,json,sys,shutil,csv
from g314596_adt_control import W,put
RS='C:/Program Files/R/R-4.6.1/bin/Rscript.exe'
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LC_ALL='',LANG='')
cfg=json.loads((W/'config.json').read_text(encoding='utf8'))
def materialize():
 src=W/'remote/prepare01';assert json.loads((src/'receipt.json').read_text())['status']=='BOUNDED_PREPARATION_COMPLETE'
 for pt in cfg['patients']:
  out=W/'patients'/pt;out.mkdir(parents=True,exist_ok=True)
  for n in ['cell_values_scores.csv.gz','fit_population_CLR.csv.gz','isotype_diagnostics.csv']:
   q=out/n;assert not q.exists();shutil.copy2(src/(pt+'_'+n),q)
  for n in ['program_coverage.csv','program_gene_coverage.csv']:
   with (src/n).open(encoding='utf8',newline='') as h:
    r=csv.DictReader(h);rows=[x for x in r if x['patient']==pt];fields=r.fieldnames
   with (out/n).open('w',encoding='utf8',newline='') as h:
    r=csv.DictWriter(h,fieldnames=fields);r.writeheader();r.writerows(rows)
 print('MATERIALIZED',len(cfg['patients']))
def gate():
 scripts=['adt_patient.R','adt_summary.R']
 p=subprocess.run([RS,'--vanilla','-e',';'.join("invisible(parse('"+(W/'code'/s).as_posix()+"'))" for s in scripts)],env=env,capture_output=True,text=True)
 assert p.returncode==0,p.stderr
 with (W/'receipts/gating_started.json').open('x') as h:json.dump(dict(pid=os.getpid(),workers=2,threads=1),h)
 def work(i):
  with (W/'logs'/f'patient_{i}.log').open('xb') as h:
   p=subprocess.run([RS,'--vanilla',str(W/'code/adt_patient.R'),str(i),str(W)],env=env,stdout=h,stderr=subprocess.STDOUT)
  print('PATIENT_EXIT',i,p.returncode,flush=True);return dict(patient=cfg['patients'][i-1],exit=p.returncode)
 with ThreadPoolExecutor(max_workers=2) as ex:res=list(ex.map(work,range(1,len(cfg['patients'])+1)))
 put(W/'receipts/gating_exit.json',res);assert all(x['exit']==0 for x in res)
def summary():
 def work(scope):
  with (W/'logs'/f'summary_{scope}.log').open('xb') as h:p=subprocess.run([RS,'--vanilla',str(W/'code/adt_summary.R'),str(W),scope],env=env,stdout=h,stderr=subprocess.STDOUT)
  print('SUMMARY_EXIT',scope,p.returncode,flush=True);return dict(scope=scope,exit=p.returncode)
 with ThreadPoolExecutor(max_workers=2) as ex:res=list(ex.map(work,['full_cd8','cluster6']))
 put(W/'receipts/summary_exit.json',res);assert all(x['exit']==0 for x in res)
if __name__=='__main__':globals()[sys.argv[1]]()
