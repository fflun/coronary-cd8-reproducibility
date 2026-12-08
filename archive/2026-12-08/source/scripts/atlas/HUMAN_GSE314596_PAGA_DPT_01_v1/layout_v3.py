"""Layout-only redraw from saved native paga_path CSV; no scientific recomputation."""
import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
from pathlib import Path
import json,hashlib,itertools
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import ListedColormap
from pypdf import PdfReader,PdfWriter
from concurrent.futures import ProcessPoolExecutor
import sys
RUN=Path(sys.argv[1]);A=RUN/'remote/analysis';OUT=RUN/'layout_v3'
CFG=json.loads((RUN/'inputs/config.json').read_text());STATES=CFG['state_ids']
COLORS=['#4477AA','#228833','#CCBB44','#EE6677','#AA3377','#66CCEE','#888888','#DDAA33','#44AA99','#882255','#999933']
plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def render(job):
 k,r=job;d=A/f'k{k}/root{r}';o=OUT/f'k{k}_root{r}';o.mkdir(parents=True,exist_ok=False)
 old=d/'all_paths_trends_and_native_heatmaps.pdf';before=sha(old);pt=pd.read_csv(d/'all13330_dpt.csv',dtype={'cluster':str});paths=pd.read_csv(A/f'k{k}/paths.csv');entries=[]
 for path in paths.itertuples():
  if not path.reachable:continue
  for scale in ['raw','zscore','minmax']:
   files=sorted(d.glob(f'native_{path.path_id}_{scale}_*.csv'),key=lambda p:int(p.stem.rsplit('_',1)[1]))
   for f in files:entries.append((path,scale,f))
 temp=o/'native_layout_pages.pdf'
 with PdfPages(temp) as pdf:
  for pi,(path,scale,f) in enumerate(entries):
   df=pd.read_csv(f,index_col=0);keys=[c for c in df if c not in ['groups','distance']];x=df[keys].to_numpy().T
   nodes=str(path.node_ids).split(',');ncounts=[int(((pt.cluster==n)&pt.DPT.notna()).sum()) for n in nodes];total=sum(ncounts);assert x.shape[1]==total-49
   fig=plt.figure(figsize=(11,max(4.6,len(keys)*.23+2.2)))
   ax=fig.add_axes([.31,.27,.54,.57]);cb=fig.add_axes([.875,.27,.018,.57]);ga=fig.add_axes([.31,.19,.54,.035]);da=fig.add_axes([.31,.12,.54,.035])
   # Saved native 50-cell average values unchanged; centers placed over original state sequence.
   im=ax.imshow(x,aspect='auto',interpolation='nearest',cmap='viridis',extent=(24.5,total-24.5,len(keys)-.5,-.5));ax.set_xlim(0,total);ax.set_yticks(range(len(keys)));ax.set_yticklabels(keys,fontsize=8);ax.set_xticks([]);fig.colorbar(im,cax=cb,label=scale)
   group=np.concatenate([np.repeat(STATES.index(n),count) for n,count in zip(nodes,ncounts)])
   ga.imshow(group[None,:],aspect='auto',interpolation='nearest',cmap=ListedColormap(COLORS),vmin=-.5,vmax=len(STATES)-.5,extent=(0,total,0,1));ga.set(xlim=(0,total),xticks=[],yticks=[],ylabel='State')
   left=0
   for n,count in zip(nodes,ncounts):ga.text(left+count/2,.5,'C'+n,ha='center',va='center',fontsize=8);left+=count
   da.imshow(df.distance.to_numpy()[None,:],aspect='auto',interpolation='nearest',cmap='Greys',vmin=0,vmax=1,extent=(24.5,total-24.5,0,1));da.set(xlim=(0,total),xticks=[],yticks=[],ylabel='DPT')
   fig.text(.5,.96,f'GSE314596 | k{k}, root{r} | {path.nodes} | {scale}',ha='center',fontsize=11)
   fig.text(.5,.90,'Native paga_path values; layout-only redraw',ha='center',fontsize=9)
   fig.text(.31,.065,'State order, then within-state DPT; 50-cell moving average. Not a global time axis.',fontsize=8)
   pdf.savefig(fig)
   if k==15 and r==2 and pi in [0,4,8,48,52,56]:fig.savefig(o/f'native_page_{pi+1}.png',dpi=160)
   plt.close(fig)
 original=PdfReader(old);new=PdfReader(temp);where=[i for i,p in enumerate(original.pages) if 'native paga_path;' in p.extract_text()]
 assert len(where)==len(entries)==len(new.pages) and len(entries)>0
 writer=PdfWriter();lookup=dict(zip(where,range(len(where))))
 for i,p in enumerate(original.pages):writer.add_page(new.pages[lookup[i]] if i in lookup else p)
 dest=o/'all_paths_trends_and_native_heatmaps_layout_v3.pdf'
 with dest.open('xb') as f:writer.write(f)
 assert len(PdfReader(dest).pages)==len(original.pages) and sha(old)==before
 rec=dict(k=k,root=r,old_sha256=before,new_sha256=sha(dest),old_preserved=True,pages=len(original.pages),replaced_layout_pages=len(entries),scientific_values_changed=False,native_csv_hashes={f.name:sha(f) for _,_,f in entries})
 (o/'layout_receipt.json').write_text(json.dumps(rec,indent=2));return dict(k=k,root=r,pages=len(original.pages))
if __name__=='__main__':
 OUT.mkdir(exist_ok=True)
 jobs=[tuple(map(int,x.split(':'))) for x in sys.argv[2:]] if len(sys.argv)>2 else list(itertools.product([15,30],[1,2,3]))
 with ProcessPoolExecutor(max_workers=2) as pool:
  for r in pool.map(render,jobs):print(json.dumps(r),flush=True)
