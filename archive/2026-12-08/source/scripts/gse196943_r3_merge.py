from pathlib import Path
import json,sys,hashlib,csv,resource,time,shutil
import numpy as np,scipy
from scipy import sparse,io
root=Path(sys.argv[1]);out=Path(__file__).resolve().parent;r2=root.parent/'R2';start=time.time()
resource.setrlimit(resource.RLIMIT_AS,(16*1024**3,16*1024**3))
def save(n,x):(out/n).write_text(json.dumps(x,indent=2))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def aggregate(x,mapping,n):
 a=x.tocoo();return sparse.coo_matrix((a.data.astype(np.int64),(mapping[a.row],a.col)),shape=(n,x.shape[1])).tocsr()
# New interface synthetic preflight before loading any research object.
assert chr(34)+'FO538757.2'+chr(34) != 'FO538757.2'
assert (chr(34)+'FO538757.2'+chr(34)).strip(chr(34)) == 'FO538757.2'
test=sparse.csr_matrix(np.array([[1,0,3],[0,2,0],[4,5,6],[1,1,1]],dtype=np.int64));mp=np.array([0,0,1,2]);tt=aggregate(test,mp,3)
assert np.array_equal(tt.toarray(),[[1,2,3],[4,5,6],[1,1,1]]) and np.array_equal(np.asarray(test.sum(axis=0)),np.asarray(tt.sum(axis=0)))
io.mmwrite(out/'synthetic.mtx',tt);assert (io.mmread(out/'synthetic.mtx').tocsr()!=tt).nnz==0
prior=json.loads((r2/'preflight/COMPLETE.json').read_text());assert prior['status']=='ENVIRONMENT_SYNTHETIC_PASS' and prior['numpy']==np.__version__ and prior['scipy']==scipy.__version__
save('PREFLIGHT.json',dict(status='PASS',research_read=False,numpy=np.__version__,scipy=scipy.__version__,prior_R2_preflight_sha256=sha(r2/'preflight/COMPLETE.json'),new_interface='integer COO row mapping/sum + MatrixMarket roundtrip',no_install=True))
pairs=json.loads((root/'inputs/merge_pairs.json').read_text());cfg=json.loads((root/'inputs/CONFIG.json').read_text());ledger=list(csv.DictReader((root/'inputs/full_feature_ledger.csv').open()))
genes=(r2/'extract/genes.txt').read_text().splitlines();cells=list(csv.DictReader((r2/'extract/cells.csv').open()));cols=np.array([int(x['original_column_1based'])-1 for x in cells]);assert len(genes)==23858 and len(cells)==21991
target={x for p in pairs for x in [p['old'],p['new']]};rawrows={};h=hashlib.sha256();n=0
with Path(cfg['source_counts']).open('rb') as f:
 header=f.readline();h.update(header);barcodes=[x.strip(chr(34)) for x in header.decode().split()];assert len(barcodes)==26352
 for line in f:
  h.update(line);n+=1;gene=line.split(None,1)[0].decode().strip(chr(34))
  assert gene==genes[n-1]
  if gene in target:
   vals=line.decode().split();v=np.array(vals[1:],dtype=np.int64);assert len(v)==26352 and (v>=0).all();rawrows[gene]=v
assert n==23858 and h.hexdigest()==cfg['counts_sha256'] and len(rawrows)==10
assert [barcodes[i] for i in cols]==[x['original_barcode'] for x in cells]
old=io.mmread(r2/'extract/counts.mtx').tocsr();assert old.shape==(23858,21991) and (old.data>=0).all() and (old.data==np.floor(old.data)).all()
old=old.astype(np.int64);pairrows=[];patientrows=[]
for p in pairs:
 a,b=rawrows[p['old']],rawrows[p['new']];assert a.sum()>0 and b.sum()>0 and not np.array_equal(a,b)
 both=int(np.sum((a>0)&(b>0)));assert both==0,'Nonexclusive positive counts require count provenance review before this pair merge'
 for g in [p['old'],p['new']]:assert np.array_equal(old[genes.index(g)].toarray().ravel(),rawrows[g][cols])
 pairrows.append(dict(**{k:v for k,v in p.items() if k!="evidence"},full_source_cells=26352,co_positive_cells=both,old_total=int(a.sum()),new_total=int(b.sum()),identical_export_rows=False,accepted=True,old_count_sha256=hashlib.sha256(a.tobytes()).hexdigest(),new_count_sha256=hashlib.sha256(b.tobytes()).hexdigest(),evidence='unique official same gene + distinct original physical rows + positive count supports disjoint in all 26352 original columns; both totals positive; selected rows exactly reproduce source; no duplicated nonzero counts'))
 for patient in sorted(set(x.split('_')[-2] for x in barcodes)):
  ii=np.array([x.split('_')[-2]==patient for x in barcodes]);patientrows.append(dict(patient=patient,old=p['old'],new=p['new'],cells=int(ii.sum()),old_UMI=int(a[ii].sum()),new_UMI=int(b[ii].sum()),co_positive=int(np.sum((a[ii]>0)&(b[ii]>0)))))
mapping=np.array([int(x['new_row_1based'])-1 for x in ledger]);newgenes=['']*23853
for x in ledger:newgenes[int(x['new_row_1based'])-1]=x['planned_symbol']
assert len(mapping)==len(genes) and set(mapping)==set(range(23853)) and len(set(newgenes))==23853
merged=aggregate(old,mapping,23853);assert (merged.data>=0).all() and merged.dtype==np.int64
assert np.array_equal(np.asarray(old.sum(axis=0)),np.asarray(merged.sum(axis=0)))
unchanged=[i for i,g in enumerate(genes) if g not in target];assert (old[unchanged]!=merged[mapping[unchanged]]).nnz==0
for p in pairs:
 a,b=genes.index(p['old']),genes.index(p['new']);assert (merged[mapping[a]]!=(old[a]+old[b])).nnz==0
io.mmwrite(out/'counts.mtx',merged);(out/'genes.txt').write_text('\n'.join(newgenes)+'\n');shutil.copy2(r2/'extract/cells.csv',out/'cells.csv');shutil.copy2(r2/'extract/cell_counts_QA.csv',out/'cell_counts_QA.csv')
for filename,rs in [('accepted_pairs.csv',pairrows),('pair_patient_counts.csv',patientrows)]:
 with (out/filename).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rs[0].keys());w.writeheader();w.writerows(rs)
oldnf=np.asarray((old>0).sum(axis=0)).ravel();newnf=np.asarray((merged>0).sum(axis=0)).ravel()
with (out/'cell_conservation.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['original_column_1based','original_barcode','full_UMI_before','full_UMI_after','nFeature_before','nFeature_after'])
 for c,u,v,nf,mf in zip(cells,np.asarray(old.sum(axis=0)).ravel(),np.asarray(merged.sum(axis=0)).ravel(),oldnf,newnf):w.writerow([c['original_column_1based'],c['original_barcode'],u,v,nf,mf])
save('COMPLETE.json',dict(status='FIVE_PAIR_COUNTS_MERGE_PASS',cells=21991,genes_before=23858,genes_after=23853,source_sha256=h.hexdigest(),input_matrix_sha256=sha(r2/'extract/counts.mtx'),output_matrix_sha256=sha(out/'counts.mtx'),all_original_rows_assigned_once=True,integer_nonnegative=True,barcodes_order_unchanged=True,full_UMI_exact_conservation=True,untouched_23848_rows_exact=True,pairs=5,nFeature_changed_cells=int(np.sum(oldnf!=newnf)),new_QC=0,elapsed=time.time()-start,peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
