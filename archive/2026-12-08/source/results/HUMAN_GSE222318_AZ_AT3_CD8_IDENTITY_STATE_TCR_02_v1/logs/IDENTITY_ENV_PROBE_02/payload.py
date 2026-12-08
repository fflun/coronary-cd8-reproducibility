from pathlib import Path
import subprocess,json
base=Path('/home/data/t130627/coronary_Tcell/atlas')
r=subprocess.run(['Rscript','-e','print(installed.packages()[,c("Package","Version")])'],capture_output=True,text=True,timeout=25)
refs=base/'data/references'
files=[str(p) for p in refs.rglob('*') if p.is_file()] if refs.exists() else []
print(json.dumps({'packages':r.stdout,'references':files[:150]}))
