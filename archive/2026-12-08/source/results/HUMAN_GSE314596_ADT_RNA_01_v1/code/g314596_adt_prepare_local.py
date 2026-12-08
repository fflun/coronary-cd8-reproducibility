from pathlib import Path
import subprocess,json,os
from g314596_adt_control import W,ROOT,put
s=Path('adt02_preflight.R').read_text(encoding='utf-8')
s=s.replace("run <- file.path(root,'results/HUMAN_CD8_ADT_CAI_02_v1')","run <- normalizePath(commandArgs(TRUE)[1])")
p=W/'code/adt_preflight.R';p.write_text(s,encoding='utf-8')
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LC_ALL='',LANG='')
with (W/'logs/local_preflight.log').open('xb') as h:r=subprocess.run(['C:/Program Files/R/R-4.6.1/bin/Rscript.exe','--vanilla',str(p),str(W)],env=e,stdout=h,stderr=subprocess.STDOUT)
put(W/'receipts/local_preflight_exit.json',dict(exit=r.returncode));print('LOCAL_PREFLIGHT_EXIT',r.returncode)
assert r.returncode==0
