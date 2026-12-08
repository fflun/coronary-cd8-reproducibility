import os,socket,subprocess,json
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
root=Path('/home/data/t130627/coronary_Tcell/atlas')
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
py=root/'results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python'
code="import sys,json,importlib.metadata as m,umap,inspect;print(json.dumps({'python':sys.version,'versions':{p:m.version(p) for p in ['numpy','scipy','numba','umap-learn','scikit-learn','pynndescent','matplotlib']},'signature':str(inspect.signature(umap.UMAP))}))"
r=subprocess.run([str(py),'-c',code],env=env,capture_output=True,text=True,timeout=55)
rcode='library(harmony);library(Seurat);print(getS3method("RunHarmony","Seurat"));print(args(harmony::RunHarmony.default));print(args(harmony::harmony_options));print(packageDescription("harmony")[c("Version","RemoteSha","URL")]);print(getS3method("RunUMAP","default"));'
s=subprocess.run(['/usr/local/bin/Rscript','-e',rcode],env=env,capture_output=True,text=True,timeout=55)
print(json.dumps({'python_path':str(py),'python_exit':r.returncode,'python_out':r.stdout,'python_err':r.stderr,'R_exit':s.returncode,'R_out':s.stdout,'R_err':s.stderr}))
