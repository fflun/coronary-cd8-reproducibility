"""Frozen descriptive lineage review: no outcome, no automated identity classifier."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import csv,gzip,hashlib,json,re,sys,shutil,datetime,subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE260657_FULL_TRANSCRIPTOME_LINEAGE_REVIEW_01_v1'
QC=ROOT/'results/HUMAN_GSE260657_WHOLE_GENE_QC_CHECK_01_v1'
OLD=ROOT/'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'
LIN=ROOT/'results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1/cell_lineage_review.csv'
HGNC=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/hgnc_complete_set.json'
SPEC=ROOT/'reports/tasks/HUMAN-GSE260657-FULL-TRANSCRIPTOME-LINEAGE-REVIEW-01_design_v1.md'
RS=Path(__file__).with_suffix('.R')
REXE='C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe'
PROGRAMS={
'T_core':'CD3D CD3E CD3G TRAC TRBC1 TRBC2',
'T_support':'CD247 LCK ZAP70 TRAT1 LAT CD2 CD5 CD6 BCL11B',
'CD8_CD4':'CD8A CD8B CD4',
'gamma_delta':'TRDC TRGC1 TRGC2',
'NK':'KLRD1 NCR1 KLRF1 FCER1G TYROBP FCGR3A NKG7 GNLY',
'myeloid':'LST1 LYZ AIF1 CSF1R LILRB1 LILRB2 CTSS FCER1G TYROBP CD68 S100A8 S100A9',
'B_plasma':'CD79A CD79B MS4A1 CD19 CD22 CD37 CD74 JCHAIN MZB1',
'endothelial':'PECAM1 VWF CDH5 KDR EMCN ESAM RAMP2 PLVAP',
'mural_stroma':'ACTA2 TAGLN MYH11 CNN1 RGS5 PDGFRB CSPG4 COL1A1 COL1A2 DCN LUM'}
PROGRAMS={k:v.split() for k,v in PROGRAMS.items()}
GENES=list(dict.fromkeys(g for v in PROGRAMS.values() for g in v))
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
def rows(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvwrite(p,r,fields=None):
 r=list(r); fields=fields or list(r[0])
 with Path(p).open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fields);w.writeheader();w.writerows(r)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def rec(p):
 p=Path(p);return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def log(e,**kw):
 with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=e,**kw),ensure_ascii=False)+'\n')
def verify_inputs():
 for x in read(OUT/'input_freeze.json'):assert rec(ROOT/x['path'])==x,x['path']
def numeric(payload,n):
 a=np.fromstring(payload.replace(b'"',b'').decode('ascii'),sep=' ',dtype=np.float64)
 assert len(a)==n and np.isfinite(a).all() and (a>=0).all() and (a==np.floor(a)).all() and (a<=np.iinfo(np.int32).max).all()
 return a.astype('<i4')
def resolve(feature,exact,ens,aliases):
 if feature in exact:return {feature},'exact_symbol'
 ids=re.findall(r'ENSG\d+',feature); syms=set().union(*(ens.get(x,set()) for x in ids)) if ids else set()
 if syms:return syms,'stable_id'
 if feature in aliases:return aliases[feature],'unambiguous_alias' if len(aliases[feature])==1 else 'ambiguous_alias'
 return set(),'unmapped'
def is_hla(f,syms):return bool(re.search(r'(^|[^A-Z])HLA[-_]',f)) or any(s.startswith('HLA-') for s in syms)
def run_r(mode):
 env=os.environ.copy();env.update(LC_ALL='C',LANG='C',OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4')
 cmd=[REXE,'--vanilla',RS.relative_to(ROOT).as_posix(),mode,OUT.relative_to(ROOT).as_posix()]
 attempt=1
 while (OUT/f'R_{mode}_attempt{attempt}.stdout.log').exists():attempt+=1
 log('R_start',mode=mode,command=cmd)
 with (OUT/f'R_{mode}_attempt{attempt}.stdout.log').open('xb') as a,(OUT/f'R_{mode}_attempt{attempt}.stderr.log').open('xb') as b:
  p=subprocess.Popen(cmd,stdout=a,stderr=b,env=env,cwd=ROOT)
  save(OUT/f'R_{mode}_attempt{attempt}_pid.json',dict(pid=p.pid,command=cmd,started=now()));rc=p.wait()
 log('R_return',mode=mode,exit_code=rc)
 assert rc==0,f'R {mode} failed: see captured logs'
def prepare():
 OUT.mkdir(exist_ok=True);assert not (OUT/'input_freeze.json').exists();log('authorized_execution_start',scope='lineage review only',technical_recovery='relative paths avoid Windows R locale corruption; prior failure retained')
 freeze=read(ROOT/'results/HUMAN_GSE260657_FULL_TRANSCRIPTOME_LINEAGE_REVIEW_01_design_v1/design_freeze.json')
 assert sha(SPEC)==freeze['sha256']
 # Synthetic checks only before input expression is processed.
 assert numeric(b'1 2 0',3).tolist()==[1,2,0]
 for bad in (b'1 -1',b'1 nan',b'1 0.3'):
  try:numeric(bad,2)
  except AssertionError:pass
  else:raise AssertionError('bad token accepted')
 assert is_hla('HLA-DRB1',set()) and is_hla('ENSG00000196126',{'HLA-DRB1'}) and not is_hla('CD3D',{'CD3D'})
 assert np.allclose(np.log1p(500000*np.array([0,2])/np.array([100,100])),[0,np.log1p(10000)])
 run_r('preflight')
 assert read(OUT/'R_preflight.json')['status']=='PASS'
 save(OUT/'python_preflight.json',dict(status='PASS',python=sys.version,numpy=np.__version__,bad_tokens_rejected=3,HLA_name_and_ID_masks=True,normalization_synthetic=True,scipy='not needed; R Matrix is used',server_used=False,CPU_max=4,memory_budget_GB=8))
 # Reuse validated whole-gene input hashes; no scientific re-QC.
 for x in read(QC/'frozen_inputs.json'):assert rec(ROOT/x['path'])==x,x['path']
 inp=[rec(SPEC),rec(Path(__file__)),rec(RS),rec(HGNC),rec(LIN),rec(QC/'cell_qc_metrics.csv'),rec(QC/'feature_classification_freeze.json'),rec(QC/'execution_freeze.json'),rec(OLD/'matrix_source_cell_bridge.json')]
 for p in read(QC/'execution_freeze.json')['patients']:
  inp.extend([rec(OLD/'sources'/f"{p['gsm']}_{p['geo_title']}.txt.gz"),rec(OLD/'feature_audit_v1b'/f"{p['gsm']}.json")])
 save(OUT/'input_freeze.json',inp)
 for name in ('PROJECT_CURRENT.md','STATUS.md'):shutil.copyfile(ROOT/name,OUT/(name+'.before'))
 docs=read(HGNC)['response']['docs'];exact={d['symbol'] for d in docs};ens={};aliases={}
 for d in docs:
  if d.get('ensembl_gene_id'):ens.setdefault(d['ensembl_gene_id'],set()).add(d['symbol'])
  for key in ('alias_symbol','prev_symbol'):
   for a in d.get(key,[]):aliases.setdefault(a,set()).add(d['symbol'])
 cls=read(QC/'feature_classification_freeze.json');mapping=[]
 for d in cls:
  f=d['feature'];syms,route=resolve(f,exact,ens,aliases);hla=is_hla(f,syms)
  ribo=any(re.match(r'^RP[SL]\d',s) for s in syms|{f})
  mapping.append(dict(feature=f,symbols=sorted(syms),route=route,hla=hla,space_allowed=not(hla or d['ercc'] or d['mt_prefix'] or d['mt_confirmed'] or ribo),marker=next(iter(syms)) if len(syms)==1 and next(iter(syms)) in GENES else None))
 # Duplicate marker features stay NA rather than silently selecting one.
 idx={g:[i for i,m in enumerate(mapping) if m['marker']==g] for g in GENES}
 valid={g:v[0] for g,v in idx.items() if len(v)==1}
 save(OUT/'feature_mapping.json',mapping)
 csvwrite(OUT/'marker_mapping.csv',[dict(marker=g,feature_indices=';'.join(map(str,idx[g])),n_features=len(idx[g]),status='EXACT_OR_UNAMBIGUOUS' if len(idx[g])==1 else 'NOT_EVALUABLE') for g in GENES])
 save(OUT/'marker_index.json',valid);save(OUT/'programs.json',PROGRAMS)
 with (OUT/'space_features.txt').open('x',encoding='utf-8') as f:f.write('\n'.join(m['feature'] for m in mapping if m['space_allowed'])+'\n')
 q=rows(QC/'cell_qc_metrics.csv');qc={(r['gsm'],r['cell']):r for r in q};blind=[];keys=[];stages=[];offset=0
 for p in read(QC/'execution_freeze.json')['patients']:
  ident=read(OLD/'feature_audit_v1b'/f"{p['gsm']}.json");bs=[]
  for c in ident['cells']:
   r=qc[p['gsm'],c];bid=f'B{len(blind)+1:05d}';bs.append(bid)
   blind.append({k:r[k] for k in ('plate','endogenous_reads','detected_endogenous_features','percent_mt_confirmed_total','percent_ercc_total')}|{'blind_id':bid})
   keys.append(dict(blind_id=bid,gsm=p['gsm'],cell=c,patient=r['patient']))
  stages.append(dict(gsm=p['gsm'],title=p['geo_title'],n_cells=len(bs),blind_ids=bs))
 assert len(blind)==7690 and len({x['blind_id'] for x in blind})==7690
 assert not any('symptom' in k.lower() or 'hla' in k.lower() for k in blind[0])
 csvwrite(OUT/'blind_cells.csv',blind);save(OUT/'identity_key_do_not_review.json',keys);save(OUT/'staging_plan.json',stages)
 save(OUT/'mapping_receipt.json',dict(n_features=len(mapping),n_HLA_masked=sum(m['hla'] for m in mapping),n_space_features=sum(m['space_allowed'] for m in mapping),n_unique_markers=len(valid),missing_or_duplicate=[g for g in GENES if g not in valid]))
 log('preflight_mapping_complete',inputs=len(inp),markers=len(valid),HLA_features_masked=sum(m['hla'] for m in mapping))
def stage_worker(p):
 mapping=read(OUT/'feature_mapping.json');valid=read(OUT/'marker_index.json');byidx={i:g for g,i in valid.items()};n=p['n_cells']
 src=OLD/'sources'/f"{p['gsm']}_{p['title']}.txt.gz";ident=read(OLD/'feature_audit_v1b'/f"{p['gsm']}.json")
 binary=OUT/'staged'/f"{p['gsm']}.bin";binary.parent.mkdir(exist_ok=True)
 markers={g:None for g in GENES};nrows=0;skipped=0
 with gzip.open(src,'rb') as f,binary.open('xb') as b:
  head=[x.strip('"') for x in next(f).decode('utf-8-sig').strip().split('\t')]
  if head[0] in ('','gene','gene_id'):head=head[1:]
  assert head==ident['cells']
  for i,line in enumerate(f):
   feat,payload=line.split(None,1);feat=feat.decode().strip('"');m=mapping[i]
   assert feat==m['feature']
   if m['hla']:skipped+=1;continue # Never parse or export HLA expression.
   if m['space_allowed'] or i in byidx:
    a=numeric(payload,n)
    if m['space_allowed']:b.write(a.tobytes());nrows+=1
    if i in byidx:markers[byidx[i]]=a.tolist()
 assert i+1==len(mapping) and nrows==sum(m['space_allowed'] for m in mapping)
 save(OUT/'staged'/f"{p['gsm']}_markers.json",dict(blind_ids=p['blind_ids'],markers=markers))
 return dict(gsm=p['gsm'],binary=binary.relative_to(ROOT).as_posix(),n_cells=n,n_features=nrows,HLA_rows_skipped_before_numeric_parse=skipped,sha256=sha(binary))
def stage():
 verify_inputs();log('staging_start',workers=4)
 with ProcessPoolExecutor(max_workers=4) as ex:
  got={}
  for f in as_completed([ex.submit(stage_worker,p) for p in read(OUT/'staging_plan.json')]):
   r=f.result();got[r['gsm']]=r;log('staged_file',gsm=r['gsm'],cells=r['n_cells']);print(r['gsm'],flush=True)
 save(OUT/'staging_manifest.json',[got[p['gsm']] for p in read(OUT/'staging_plan.json')])
 meta=rows(OUT/'blind_cells.csv');raw=[]
 for p in read(OUT/'staging_plan.json'):
  d=read(OUT/'staged'/f"{p['gsm']}_markers.json")
  for j,bid in enumerate(d['blind_ids']):raw.append(dict(blind_id=bid,**{g:d['markers'][g][j] if d['markers'][g] is not None else 'NA' for g in GENES}))
 assert [r['blind_id'] for r in raw]==[r['blind_id'] for r in meta]
 csvwrite(OUT/'blind_marker_counts.csv',raw)
 norm=[dict(blind_id=r['blind_id'],**{g:float(np.log1p(500000*r[g]/int(m['endogenous_reads']))) if r[g]!='NA' else 'NA' for g in GENES}) for r,m in zip(raw,meta)]
 csvwrite(OUT/'blind_marker_logexpression.csv',norm)
 log('staging_complete',cells=len(raw))
def space():verify_inputs();run_r('space')
if __name__=='__main__':
 sys.stdout.reconfigure(encoding='utf-8')
 try:{'prepare':prepare,'stage':stage,'space':space}[sys.argv[1]]()
 except Exception as e:
  if OUT.exists():log('error',phase=sys.argv[1],type=type(e).__name__,message=str(e))
  raise
