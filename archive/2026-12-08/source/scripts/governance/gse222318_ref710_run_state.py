from pathlib import Path
import os,json,subprocess
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1')
hits=[];count=0
if root.exists():
 for directory,dirs,files in os.walk(root,followlinks=False):
  dirs[:]=[d for d in dirs if d!='cellranger-5.0.1' and not (Path(directory)/d).is_symlink()]
  count+=1
  for name in files:
   if '7.1' in name or name=='reference.json':
    f=Path(directory)/name;hits.append(dict(path=str(f),bytes=f.stat().st_size))
  if count>1000:break
ps=subprocess.run(['ps','-u',str(os.getuid()),'-o','pid=,comm=,args='],capture_output=True,text=True,timeout=8)
processes=[]
for line in ps.stdout.splitlines():
 fields=line.strip().split(None,2)
 if len(fields)==3 and any(s in fields[1].lower() for s in ['cellranger','mrp','vdj_asm']) and str(root) in fields[2]:processes.append(dict(pid=fields[0],command=fields[1]))
print(json.dumps(dict(reference_candidates=hits,directories_checked=count,truncated=count>1000,new_run_exists=(root/'run_ref710_01').exists(),matching_vdj_processes=processes,ps_exit=ps.returncode)))
