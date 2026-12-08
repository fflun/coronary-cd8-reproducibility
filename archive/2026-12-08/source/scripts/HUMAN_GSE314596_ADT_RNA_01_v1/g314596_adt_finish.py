from concurrent.futures import ThreadPoolExecutor
from g314596_adt_local_run import W,RS,env,put
import subprocess
def work(scope):
 for name in ['adt_additional.R','adt_figures_reused.R','adt_figures_ABCU.R']:
  log=W/'logs'/(name+'_'+scope+'.log')
  with log.open('xb') as h:r=subprocess.run([RS,'--vanilla',str(W/'code'/name),str(W),scope],env=env,stdout=h,stderr=subprocess.STDOUT)
  print('EXIT',scope,name,r.returncode,flush=True)
  if r.returncode: return dict(scope=scope,script=name,exit=r.returncode)
 return dict(scope=scope,exit=0)
if __name__=='__main__':
 with ThreadPoolExecutor(max_workers=2) as ex:res=list(ex.map(work,['full_cd8','cluster6']))
 put(W/'receipts/finishing_exit.json',res);assert all(x['exit']==0 for x in res)
