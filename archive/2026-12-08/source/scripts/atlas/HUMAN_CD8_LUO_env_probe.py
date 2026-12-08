import subprocess,json,socket
from pathlib import Path
assert socket.gethostname()=='staru06-server'
old=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MA_S1_v1/run01/report/task_library')
rcode='.libPaths(c('+json.dumps(str(old))+',.libPaths()));cat("UCell",requireNamespace("UCell",quietly=TRUE),"\\n");if(requireNamespace("UCell",quietly=TRUE)){cat(as.character(packageVersion("UCell")),find.package("UCell"),"\\n");print(formals(UCell::ScoreSignatures_UCell));print(UCell::ScoreSignatures_UCell)}'
p=subprocess.run(['/usr/local/bin/Rscript','-e',rcode],capture_output=True,text=True,timeout=45)
print(json.dumps(dict(exit=p.returncode,out=p.stdout,err=p.stderr,cache_exists=(old.parent/'UCell_2.14.0.tar.gz').exists())))
