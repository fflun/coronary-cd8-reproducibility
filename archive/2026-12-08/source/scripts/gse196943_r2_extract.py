from pathlib import Path
import sys,json,csv,gzip,hashlib,time,resource,array
import numpy as np
from scipy import sparse
from scipy.io import mmwrite
root=Path(sys.argv[1]);out=root/'extract';out.mkdir(exist_ok=True)
assert json.loads((root/'preflight/COMPLETE.json').read_text())['status']=='ENVIRONMENT_SYNTHETIC_PASS'
cfg=json.loads((root/'inputs/CONFIG.json').read_text());start=time.time()
resource.setrlimit(resource.RLIMIT_AS,(16*1024**3,16*1024**3))
with gzip.open(root/'inputs/published_members.csv.gz','rt') as f:md=list(csv.DictReader(f))
ii=np.array([int(x['original_column_1based'])-1 for x in md]);assert len(ii)==21991 and len(set(ii))==21991
data=array.array('i');indices=array.array('i');indptr=[0];genes=[];hh=hashlib.sha256();p=Path(cfg['source_counts']);before=p.stat()
with p.open('rb') as f:
 line=f.readline();hh.update(line);keys=[x.strip('"') for x in line.decode().split()]
 assert len(keys)==26352 and all(keys[i]==m['original_barcode'] for i,m in zip(ii,md))
 for k,line in enumerate(f,1):
  hh.update(line);g,sep,values=line.partition(b' ');assert sep
  a=np.fromstring(values,sep=' ',dtype=np.int32);assert len(a)==26352
  selected=a[ii];nz=np.flatnonzero(selected);data.frombytes(selected[nz].astype(np.int32).tobytes());indices.frombytes(nz.astype(np.int32).tobytes());indptr.append(len(data));genes.append(g.decode().strip('"'))
  if k%5000==0:(out/'PROGRESS.json').write_text(json.dumps(dict(rows=k,seconds=time.time()-start)))
assert hh.hexdigest()==cfg['counts_sha256'];assert len(genes)==23858 and len(set(genes))==23858
m=sparse.csr_matrix((np.frombuffer(data,dtype=np.int32),np.frombuffer(indices,dtype=np.int32),np.array(indptr,dtype=np.int64)),shape=(len(genes),len(md)))
mmwrite(str(out/'counts.mtx'),m,field='integer');(out/'genes.txt').write_text('\n'.join(genes)+'\n')
with (out/'cells.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(md[0]));w.writeheader();w.writerows(md)
totals=np.asarray(m.sum(axis=0)).ravel();features=np.asarray((m>0).sum(axis=0)).ravel()
with (out/'cell_counts_QA.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['original_column_1based','full_UMI','nFeature']);w.writerows(zip(ii+1,totals,features))
after=p.stat();assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns)
(out/'COMPLETE.json').write_text(json.dumps(dict(status='ORIGINAL_COUNTS_SUBSET_EXPORTED',cells=len(md),genes=len(genes),nnz=m.nnz,source_sha256=hh.hexdigest(),source_stat_unchanged=True,first_gene=genes[0],elapsed_seconds=time.time()-start,peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,new_filter=False,AB_starts=0,DE_starts=0,GSEA_starts=0),indent=2));print('EXTRACT_COMPLETE')
