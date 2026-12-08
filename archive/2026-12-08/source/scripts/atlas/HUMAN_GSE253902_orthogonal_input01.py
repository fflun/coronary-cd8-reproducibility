"""Bounded read-only input audit. No target calling or changes to existing analysis."""
import argparse, csv, gzip, hashlib, io, json, os, re, sys, threading, time
import urllib.request, urllib.error
from pathlib import Path
from datetime import datetime, timezone
import concurrent.futures
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE253902-TPEX-ORTHOGONAL-INPUT-FEASIBILITY-01'
RUN = ROOT/'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1'
INPUT = RUN/'input'; LOG = RUN/'execution.jsonl'
LOCK = threading.Lock(); STOP = threading.Event()
META = ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE253902_metadata.txt'
PANEL = ROOT/'results/tables/HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_ADT_panel_registry_v1.csv'
SCOPE = ROOT/'reports/tasks'/f'{TASK}_scope_v1.md'
PROTECTED = [ROOT/'STATUS.md',ROOT/'PROJECT_CURRENT.md',
 ROOT/'results/tables/atlas_CD8_target01_cell_proposed_status.csv',
 ROOT/'results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv',
 ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_core_reviewed_v1.csv',
 ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_core_cell_metadata_three_resolutions.csv.gz',
 ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_core_cell_scores_and_layers.csv.gz',META,PANEL,SCOPE]
MARKERS = {
 'PD-1':'CD279_PD-1_ADT','TIM-3':'CD366_Tim-3_ADT','SLAMF6':'CD352_NTB-A_ADT',
 'CD3':'CD3_ADT','CD8':'CD8_ADT','CD4':'CD4_ADT','CD45RA':'CD45RA_ADT','CD45RO':'CD45RO_ADT',
 'CCR7':'CD197_CCR7_ADT','CD62L':'CD62L_ADT','IL7R':'CD127_IL-7Ralpha_ADT',
 'CD27':'CD27_ADT','CD28':'CD28_ADT','CD95':'CD95_Fas_ADT','CD44':'CD44_ADT',
 'TIGIT':'TIGIT_VSTM3_ADT','LAG3':'CD223_LAG-3_ADT','CD39':'CD39_ADT',
 'CD69':'CD69_ADT','CD137':'CD137_4-1BB_ADT','CD103':'CD103_Integrin_alphaE_ADT'}
TGENES = ['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2']
LINEAGE = TGENES+['CD8A','CD8B','CD4','TRDC','TRGC1','TRGC2','TYROBP','FCER1G','FCGR3A']

def now(): return datetime.now(timezone.utc).isoformat()
def sha(p):
 with Path(p).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,obj):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f: json.dump(obj,f,ensure_ascii=False,indent=2)
def table(p,rows):
 assert rows
 with Path(p).open('x',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def log(event,**kw):
 row=dict(time=now(),event=event,**kw)
 with LOCK:
  with LOG.open('a',encoding='utf-8') as f: f.write(json.dumps(row,ensure_ascii=False)+'\n')
  print(json.dumps(row,ensure_ascii=False),flush=True)
def snapshot(): return [dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in PROTECTED]
def parse_meta():
 entries=[]
 for block in META.read_text(encoding='utf-8').split('^SAMPLE = ')[1:]:
  lines=block.splitlines();d={}
  for line in lines[1:]:
   if line.startswith('!') and ' = ' in line:
    k,v=line[1:].split(' = ',1);d.setdefault(k,[]).append(v)
  if ', GEX' not in d['Sample_title'][0]:continue
  chars=dict(x.split(': ',1) for x in d['Sample_characteristics_ch1'])
  urls=[v.replace('ftp://','https://',1) for k,vs in d.items() if k.startswith('Sample_supplementary_file') for v in vs if v!='NONE']
  entries.append(dict(gsm=lines[0],adt_gsm='GSM'+str(int(lines[0][3:])+1),patient=d['Sample_title'][0].split(',')[0],symptom=chars['symptom presence'],urls=urls))
 assert len(entries)==6 and len({r['patient'] for r in entries})==6
 return entries

def fetch(url,large=False):
 p=INPUT/url.rsplit('/',1)[-1];rec=p.with_name(p.name+'.receipt.json')
 if p.exists():
  assert rec.exists(),'Unverified existing file'
  r=json.loads(rec.read_text());assert r['sha256']==sha(p) and r['bytes']==p.stat().st_size
  return p
 if (RUN/'NETWORK_STOP.json').exists():raise RuntimeError('Network stop active; user recovery required')
 for attempt in (1,2):
  if STOP.is_set():raise RuntimeError('Network stop active')
  partial=p.with_name(p.name+f'.attempt{attempt}.partial');start=now();t0=time.monotonic();expected=None
  log('DOWNLOAD_BEGIN',url=url,attempt=attempt,partial=partial.name)
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ScientificInputAudit/1.0'}),timeout=40) as resp,partial.open('xb') as f:
    expected=int(resp.headers['Content-Length']) if resp.headers.get('Content-Length') else None
    while True:
     if STOP.is_set():raise RuntimeError('Peer network stop; no further transfer')
     b=resp.read(262144)
     if not b:break
     f.write(b)
     if time.monotonic()-t0>(600 if large else 100):raise TimeoutError('Bounded file-transfer deadline exceeded')
   if expected is not None:assert partial.stat().st_size==expected,'Content-Length mismatch'
   with gzip.open(partial,'rb') as f:
    while f.read(1048576):pass
   r=dict(url=url,start=start,end=now(),bytes=partial.stat().st_size,expected_bytes=expected,sha256=sha(partial),gzip_integrity=True,attempt=attempt)
   partial.rename(p);save(rec,r);log('DOWNLOAD_COMPLETE',**r);return p
  except Exception as e:
   log('DOWNLOAD_ERROR',url=url,attempt=attempt,error=repr(e),start=start,end=now(),partial_bytes=partial.stat().st_size if partial.exists() else 0)
   hard=STOP.is_set() or isinstance(e,urllib.error.HTTPError) and e.code in (401,403,404,429)
   if hard or attempt==2:
    STOP.set()
    with LOCK:
     if not (RUN/'NETWORK_STOP.json').exists():save(RUN/'NETWORK_STOP.json',dict(time=now(),url=url,attempt=attempt,error=repr(e)))
    raise
   log('RETRY_WAIT',seconds=60,url=url);time.sleep(60)
 raise RuntimeError('unreachable')

def preflight():
 RUN.mkdir(exist_ok=False);INPUT.mkdir()
 a=np.array([[0,1,3],[2,0,1]],dtype=np.int64)
 b=gzip.compress(b'%%MatrixMarket matrix coordinate integer general\n2 3 4\n1 2 1\n1 3 3\n2 1 2\n2 3 1\n')
 lines=gzip.decompress(b).decode().splitlines();out=np.zeros((2,3),dtype=np.int64)
 for line in lines[2:]:
  i,j,x=map(int,line.split());out[i-1,j-1]=x
 assert np.array_equal(a,out)
 save(RUN/'environment_preflight.json',dict(status='PASS',synthetic_only=True,python=sys.version,numpy=np.__version__,matrix_parser='streamed MatrixMarket integer coordinate',scope_sha256=sha(SCOPE),time=now(),scipy_required=False))
 save(RUN/'protected_pre.json',snapshot())
 save(RUN/'sample_mapping.json',parse_meta())
 log('PRECHECK_PASS',notes='rg inaccessible; system read-only discovery used. scipy unavailable; only numpy and standard-library MatrixMarket streaming needed, no algorithm substituted.',new_target_scoring=False)

def small():
 rows=[]
 for s in parse_meta():
  for u in s['urls']:
   if 'matrix.mtx' not in u:fetch(u)
  fp=INPUT/next(u.rsplit('/',1)[-1] for u in s['urls'] if 'features' in u)
  bp=INPUT/next(u.rsplit('/',1)[-1] for u in s['urls'] if 'barcodes' in u)
  with gzip.open(fp,'rt') as f:features=[line.rstrip('\n\r').split('\t') for line in f]
  with gzip.open(bp,'rt') as f:barcodes=f.read().splitlines()
  assert all(barcodes) and len(set(barcodes))==len(barcodes)
  assert len({x[0] for x in features})==len(features)
  adt=[x for x in features if len(x)>2 and x[2]=='Antibody Capture' or x[1].endswith('_ADT')]
  r=dict(patient=s['patient'],gsm=s['gsm'],adt_gsm=s['adt_gsm'],symptom=s['symptom'],feature_rows=len(features),barcode_rows=len(barcodes),feature_column_counts=sorted(set(map(len,features))),adt_feature_rows=len(adt),feature_types=sorted({x[2] for x in features if len(x)>2}),matrix_read=False)
  rows.append(r);save(RUN/(s['gsm']+'_small.json'),r);log('SMALL_VERIFIED',**r)
 table(RUN/'small_input_summary.csv',rows)
 save(RUN/'small_complete.json',dict(status='COMPLETE',n_samples=len(rows),time=now()))

def stats(x):
 if not len(x):return dict(n=0,nonzero=0,zero_fraction=None,median=None,q90=None,q99=None,maximum=None,above_background_positive='NOT_ESTABLISHED')
 return dict(n=len(x),nonzero=int(np.count_nonzero(x)),zero_fraction=float(np.mean(x==0)),median=float(np.median(x)),q90=float(np.quantile(x,.90)),q99=float(np.quantile(x,.99)),maximum=int(x.max()),above_background_positive='NOT_ESTABLISHED')

def audit_sample(s):
 log('SAMPLE_AUDIT_BEGIN',patient=s['patient'])
 p=fetch(next(u for u in s['urls'] if 'matrix.mtx' in u),large=True)
 dest=RUN/s['gsm'];dest.mkdir(exist_ok=False)
 fp=INPUT/next(u.rsplit('/',1)[-1] for u in s['urls'] if 'features' in u)
 bp=INPUT/next(u.rsplit('/',1)[-1] for u in s['urls'] if 'barcodes' in u)
 with gzip.open(fp,'rt') as f:features=[line.rstrip('\n\r').split('\t') for line in f]
 with gzip.open(bp,'rt') as f:barcodes=f.read().splitlines()
 symbols=[x[1] for x in features];assert len(set(symbols))==len(symbols)
 rna=np.array([x[2]=='Gene Expression' for x in features]);adt=~rna
 assert set(x[2] for x in features)=={'Gene Expression','Antibody Capture'}
 wanted=[i for i,x in enumerate(features) if adt[i] or x[1] in LINEAGE]
 wanted_index=np.full(len(features),-1,dtype=np.int64);wanted_index[wanted]=np.arange(len(wanted))
 data=np.zeros((len(wanted),len(barcodes)),dtype=np.int64)
 rna_sum=np.zeros(len(barcodes),dtype=np.int64);adt_sum=rna_sum.copy();rna_detect=rna_sum.copy();adt_detect=rna_sum.copy()
 keys=[];read_nnz=0;explicit_zeros=0
 with gzip.open(p,'rb') as f:
  header=f.readline().decode().strip();assert header=='%%MatrixMarket matrix coordinate integer general',header
  line=f.readline()
  while line.startswith(b'%'):line=f.readline()
  nr,nc,nnz=map(int,line.split());assert (nr,nc)==(len(features),len(barcodes))
  while True:
   chunk=f.readlines(4000000)
   if not chunk:break
   z=np.fromstring(b''.join(chunk).decode('ascii'),sep=' ',dtype=np.float64)
   assert z.size==len(chunk)*3 and np.isfinite(z).all() and np.equal(z,np.floor(z)).all() and z.max()<2**53
   z=z.astype(np.int64).reshape(-1,3);ir=z[:,0]-1;jc=z[:,1]-1;v=z[:,2]
   assert np.all((ir>=0)&(ir<nr)&(jc>=0)&(jc<nc)&(v>=0))
   keys.append(jc*nr+ir);read_nnz+=len(v);explicit_zeros+=int(np.count_nonzero(v==0))
   rr=rna[ir];aa=~rr
   np.add.at(rna_sum,jc[rr],v[rr]);np.add.at(adt_sum,jc[aa],v[aa])
   np.add.at(rna_detect,jc[rr],(v[rr]>0).astype(np.int64));np.add.at(adt_detect,jc[aa],(v[aa]>0).astype(np.int64))
   w=wanted_index[ir];valid=w>=0;data[w[valid],jc[valid]]=v[valid]
 assert read_nnz==nnz
 k=np.concatenate(keys);assert len(np.unique(k))==nnz,'Duplicate coordinates; do not sum silently'
 del keys,k
 selected_names=np.array([symbols[i] for i in wanted])
 def gene(name):
  ii=np.flatnonzero(selected_names==name);assert len(ii)==1,('Missing/ambiguous lineage gene',name);return data[ii[0]]
 t_hits=sum((gene(g)>0).astype(int) for g in TGENES)
 tt=t_hits>=2;ab=tt&(gene('CD8A')>0)&(gene('CD8B')>0);bb=tt&(gene('CD8B')>0);broad=tt&((gene('CD8A')>0)|(gene('CD8B')>0))
 gd=sum((gene(g)>0).astype(int) for g in ['TRDC','TRGC1','TRGC2'])>=2
 innate=sum((gene(g)>0).astype(int) for g in ['TYROBP','FCER1G','FCGR3A'])>=2
 groups={'all_barcodes':np.ones(nc,dtype=bool),'T_evidence_proxy':tt,'CD8AB_proxy':ab,'CD8B_supported_proxy':bb,'broader_CD8_detection_proxy':broad}
 np.savez_compressed(dest/'selected_input_counts.npz',counts=data,feature_names=selected_names,barcodes=np.array(barcodes),rna_umi=rna_sum,adt_umi=adt_sum,rna_nfeature=rna_detect,adt_nfeature=adt_detect,T_hits=t_hits,T_proxy=tt,CD8AB_proxy=ab,CD8B_proxy=bb,CD8_broad_proxy=broad,gamma_delta_boundary=gd,innate_boundary=innate)
 summary=dict(patient=s['patient'],gex_gsm=s['gsm'],adt_gsm=s['adt_gsm'],symptom=s['symptom'],n_barcodes=nc,n_RNA_features=int(rna.sum()),n_ADT_features=int(adt.sum()),n_raw_RNA_nonzero_cells=int(np.count_nonzero(rna_sum)),n_raw_ADT_nonzero_cells=int(np.count_nonzero(adt_sum)),n_both_modalities_nonzero=int(np.count_nonzero((rna_sum>0)&(adt_sum>0))),exact_RNA_ADT_column_pairing=nc,n_T_evidence_proxy=int(tt.sum()),n_CD8AB_proxy=int(ab.sum()),n_CD8B_supported_proxy=int(bb.sum()),n_broader_CD8_detection_proxy=int(broad.sum()),n_CD8AB_gamma_delta_boundary=int((ab&gd).sum()),n_CD8AB_innate_boundary=int((ab&innate).sum()),n_CD8B_gamma_delta_boundary=int((bb&gd).sum()),n_CD8B_innate_boundary=int((bb&innate).sum()),n_CD8AB_ADT_nonzero=int((ab&(adt_sum>0)).sum()),n_CD8B_ADT_nonzero=int((bb&(adt_sum>0)).sum()),author_CD8_annotation='NOT_AVAILABLE_IN_GEO_TRIPLES',formal_conventional_CD8='NOT_ESTABLISHED',cell_filtering='NONE',Tpex_calling='NOT_RUN')
 panels=[];signals=[]
 choices=list(MARKERS.items())+[(x[0],x[1]) for x in features if x[0].startswith('IsoCtrl')]
 for marker,name in choices:
  ix=np.flatnonzero(selected_names==name)
  assert len(ix)<=1
  present=bool(len(ix));fid=features[wanted[int(ix[0])]][0] if present else None
  panels.append(dict(patient=s['patient'],marker=marker,feature_id=fid,exact_symbol=name,matrix_present=present,feature_type='Antibody Capture' if present else None,meaning='MEASURED_COUNTS' if present else 'NOT_MEASURED',background_calibrated='NO'))
  for gn,mask in groups.items():
   st=stats(data[ix[0],mask]) if present else {k:None for k in stats(np.array([]))}
   signals.append(dict(patient=s['patient'],marker=marker,feature_symbol=name,population=gn,matrix_present=present,**st))
 table(dest/'protein_presence.csv',panels);table(dest/'protein_technical_signal.csv',signals)
 cells=[dict(patient=s['patient'],barcode=b,cell_key=s['patient']+'|'+b,T_hits=int(t_hits[j]),CD8AB_proxy=bool(ab[j]),CD8B_supported_proxy=bool(bb[j]),broader_CD8_detection_proxy=bool(broad[j]),gamma_delta_boundary=bool(gd[j]),innate_boundary=bool(innate[j]),RNA_UMI=int(rna_sum[j]),ADT_UMI=int(adt_sum[j])) for j,b in enumerate(barcodes)]
 table(dest/'barcode_pairing_and_coverage_proxies.csv',cells)
 qc=dict(patient=s['patient'],header=header,features=nr,barcodes=nc,nnz_expected=nnz,nnz_actual=read_nnz,duplicate_coordinates=0,explicit_zero_entries=explicit_zeros,nonnegative_integer_values=True,gzip_integrity=True,barcode_unique=True,feature_ID_unique=True,feature_symbol_unique=True,RNA_ADT_pairing='SAME_FILE_EXACT_COLUMN_NO_TRANSFORM',matrix_sha256=sha(p),matrix_bytes=p.stat().st_size,scope_sha256=sha(SCOPE))
 save(dest/'matrix_QC.json',qc);save(dest/'patient_summary.json',summary)
 log('SAMPLE_AUDIT_COMPLETE',**summary)
 return summary,panels,signals,qc

def matrices():
 assert (RUN/'small_complete.json').exists()
 log('RESOURCE_PLAN',workers=2,internal_threads=1,total_memory_budget_GB=8,location='local',server_used=False,scientific_analysis=False)
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:results=list(ex.map(audit_sample,parse_meta()))
 table(RUN/'patient_coverage.csv',[x[0] for x in results]);table(RUN/'protein_presence.csv',[r for x in results for r in x[1]])
 table(RUN/'protein_technical_signal.csv',[r for x in results for r in x[2]]);table(RUN/'matrix_QC.csv',[x[3] for x in results])
 pre=json.loads((RUN/'protected_pre.json').read_text());post=snapshot();assert pre==post,'Protected input drift'
 save(RUN/'protected_post.json',post)
 save(RUN/'execution_complete.json',dict(time=now(),status='INPUT_AUDIT_EXECUTION_COMPLETE',patients=6,protected_unchanged=len(pre),Tpex_scoring=False,normalization=False,downstream=False))
 log('COMPLETE',status='AWAITING_CONTROLLER_INTERPRETATION',protected_files_unchanged=len(pre))

if __name__=='__main__':
 sys.stdout.reconfigure(encoding='utf-8')
 parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['preflight','small','matrices']);args=parser.parse_args()
 try:
  if args.mode=='preflight':preflight()
  elif args.mode=='small':small()
  elif args.mode=='matrices':matrices()
 except Exception as e:
  if RUN.exists():log('STOP',mode=args.mode,error=repr(e))
  raise
