
import os,json,subprocess
from pathlib import Path
root=Path('/home/data/t130627/coronary_Tcell')
hits=[]
for base,dirs,files in os.walk(root):
 dirs[:]=[d for d in dirs if d not in ['.git','site-packages','node_modules','R-library','R_libs','library','__pycache__']]
 for n in dirs+files:
  if any(t in n for t in ['253902','RPE008','GSM8029950','ADT_CAI_02']):hits.append(str(Path(base)/n))
libs=[p for p in [Path('/home/data/t130627/R_libs'),Path('/home/data/t130627/R')] if p.exists()]
libdirs=[str(p) for p in libs]
for p in libs:
 libdirs.extend(str(q.parent) for q in p.glob('**/mixtools/DESCRIPTION'))
 libdirs.extend(str(q.parent.parent) for q in p.glob('**/Seurat/DESCRIPTION'))
rc='.libPaths(c("/home/data/t130627/R_libs",.libPaths()));cat(paste(.libPaths(),collapse="\n"),"\n");for(p in c("mixtools","foreach","AdaptGauss","mclust","ggplot2","Matrix","jsonlite","Seurat","data.table","digest"))cat(p,if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else"MISSING","\n")'
r=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',rc],capture_output=True,text=True,timeout=40)
print(json.dumps(dict(relevant_paths=hits,library_candidates=libdirs,R_exit=r.returncode,R_stdout=r.stdout,R_stderr=r.stderr)))
