from pathlib import Path
import csv,json,hashlib,time,resource
import numpy as np
import sys
root=Path(sys.argv[1]);out=root/'fingerprint';out.mkdir(exist_ok=True)
genes=(root/'trace/raw_genes.txt').read_text().splitlines();gset=set(genes)
p=Path('/home/data/t130627/project_TLO/data_raw/ASCVD/unused/GSE196943_gz/GSE196943/GSE196943_counts_matrix.txt')
start=time.time();seen=[]
with p.open('rb') as f:
 keys=[s.strip('"') for s in f.readline().decode().split()];hs=[hashlib.sha256() for _ in keys]
 for line in f:
  g,_,vals=line.partition(b' ');g=g.decode().strip('"')
  if g not in gset:continue
  seen.append(g);a=np.fromstring(vals,sep=' ',dtype=np.int64)
  for j in np.flatnonzero(a): hs[j].update((g+'='+str(a[j])+'\n').encode())
assert seen==genes,'Feature order mismatch; no positional mapping allowed'
rows=[dict(column_1based=i+1,barcode=keys[i],sha256=h.hexdigest()) for i,h in enumerate(hs)]
with (out/'original_fingerprints.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/'COMPLETE.json').write_text(json.dumps(dict(features=len(genes),cells=len(keys),seconds=time.time()-start,peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,DE_starts=0,GSEA_starts=0)))
