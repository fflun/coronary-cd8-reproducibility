"""Read-only bounded inventory inside this project's result trees; no symlink following."""
from pathlib import Path
import os,json,time,hashlib
roots=[Path('/home/data/t130627/coronary_Tcell/atlas/results'),Path('/home/data/t130627/coronary_Tcell/results')]
hits=[];errors=[];counts={};skipped=[];truncated=False;start=time.monotonic()
for root in roots:
 if not root.exists():counts[str(root)]='NOT_PRESENT';continue
 count=0
 def onerror(e):errors.append(dict(path=e.filename,error=type(e).__name__))
 for directory,dirs,files in os.walk(root,followlinks=False,onerror=onerror):
  count+=1
  kept=[]
  for d in dirs:
   q=Path(directory)/d
   if q.is_symlink() or d in ['software','R-library','node_modules','.git','anaconda','site-packages']:
    skipped.append(str(q));continue
   kept.append(d)
  dirs[:]=kept
  here=Path(directory)
  if here.name=='vdj_reference' or 'reference.json' in files or any(n in files for n in ['all_contig_annotations.csv','filtered_contig_annotations.csv','clonotypes.csv']):
   item=dict(path=str(here),files=[n for n in files if n in ['reference.json','all_contig_annotations.csv','filtered_contig_annotations.csv','clonotypes.csv']])
   ref=here/'reference.json'
   if ref.is_file() and not ref.is_symlink() and ref.stat().st_size<65536:
    data=ref.read_bytes();item['reference_json_sha256']=hashlib.sha256(data).hexdigest()
    try:item['reference_metadata']=json.loads(data)
    except Exception as e:item['parse_error']=type(e).__name__
   hits.append(item)
  if count>=30000 or time.monotonic()-start>30:
   truncated=True;break
 counts[str(root)]=count
 if truncated:break
print(json.dumps(dict(scope='only own project result trees; no software/test references or other users',roots=[str(x) for x in roots],directory_counts=counts,hits=hits,skipped=skipped,errors=errors,truncated=truncated,elapsed_seconds=time.monotonic()-start,real_research_objects_read=0)))
