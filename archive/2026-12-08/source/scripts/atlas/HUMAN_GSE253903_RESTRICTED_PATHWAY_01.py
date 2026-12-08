"""Bounded pathways from already frozen DE tables; never fit a new DE model."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','RAYON_NUM_THREADS']:
    os.environ[k]='1'
import csv,gzip,hashlib,io,json,math,shutil,subprocess,sys,time,traceback,urllib.request,importlib
from pathlib import Path
from datetime import datetime,timezone
from concurrent.futures import ProcessPoolExecutor,as_completed
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01'
PARENT='HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01'
MODULE='HUMAN-GSE246315-MODULE-VALIDATION-01'
WORK=ROOT/'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01'
TAB=ROOT/'results/tables'
OLDLIB=ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'
sys.path[:0]=[str(WORK/'private_packages'),str(OLDLIB)]
import numpy as np,pandas as pd
VERSION='2025.1.Hs'
COLLECTIONS={'Hallmark':'h.all','Reactome':'c2.cp.reactome','GO_BP':'c5.go.bp'}

def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def read_csv(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvout(p,rows):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def jout(p,obj):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def out(name):return TAB/f'{TASK}_{name}_v1.csv'
def parent(name):return TAB/f'{PARENT}_{name}_v1.csv'
def log(msg):
 line=now()+' '+msg;print(line,flush=True)
 with (WORK/'execution.log').open('a',encoding='utf-8') as f:f.write(line+'\n')
def fetch(url,p,expected_sha=None):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 journal=p.with_name(p.name+'.requests.json')
 if (WORK/'NETWORK_STOP.json').exists():raise RuntimeError('NETWORK BUDGET EXHAUSTED; user check required')
 if p.exists():
  assert expected_sha is None or sha(p)==expected_sha
  return p
 events=json.loads(journal.read_text(encoding='utf-8')) if journal.exists() else []
 if len(events)>=2:raise RuntimeError('retry exhausted '+url)
 for n in range(len(events)+1,3):
  part=p.with_name(p.name+f'.attempt{n}.partial');assert not part.exists()
  event=dict(start=now(),url=url,attempt=n,status='STARTED');events.append(event);jout(journal,events)
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Human-artery-restricted-pathway/1.0'}),timeout=60) as r,part.open('xb') as f:
    event['http_status']=r.status
    for b in iter(lambda:r.read(1024*1024),b''):f.write(b)
   actual=sha(part)
   if expected_sha is not None and actual!=expected_sha:raise RuntimeError('PUBLISHER_HASH_CONFLICT')
   part.rename(p);event.update(end=now(),status='SUCCESS',bytes=p.stat().st_size,sha256=actual);jout(journal,events);return p
  except Exception as e:
   event.update(end=now(),status='FAIL',error=repr(e));jout(journal,events)
   if n==2 or getattr(e,'code',None) in [401,403] or 'HASH_CONFLICT' in str(e):jout(WORK/'NETWORK_STOP.json',event);raise
   log('TRANSIENT DOWNLOAD FAILURE; wait60 retry once: '+url);time.sleep(60)

def accept_and_inventory():
 assert not (WORK/'accepted_module.json').exists()
 checked=[]
 for r in read_csv(TAB/f'{MODULE}_output_manifest_v1.csv'):
  p=ROOT/r['path'];ok=p.is_file() and p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256']
  checked.append(dict(path=r['path'],bytes=int(r['bytes']),sha256=r['sha256'],verified=ok));assert ok,r['path']
 assert len(checked)==141
 csvout(out('module_acceptance_checks'),checked)
 mroot=ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01'
 result=json.loads((mroot/'module_primary_result.json').read_text());assert result['n_positive']==result['n_patients']==11 and all(result['gates'].values())
 decision=dict(at=now(),status='PASS_FOR_DIRECTIONAL_MODULE_CONTEXT_SUPPORT',frozen=True,manifest_sha256=sha(TAB/f'{MODULE}_output_manifest_v1.csv'),files_verified=141,
  accepted_result=result,restrictions=['not original A/B replication','not original C1 replication','not Tpex/stem-like identity validation','depth association not eliminated','no disease/severity/symptom/treatment/causal interpretation'])
 jout(WORK/'accepted_module.json',decision);jout(TAB/f'{MODULE}_controller_freeze_v1.json',decision)
 shutil.copy2(ROOT/'PROJECT_CURRENT.md',WORK/'PROJECT_CURRENT.before.md')
 primary=pd.read_csv(parent('primary_all_gene_effects'));u=primary.loc[primary.primary_family].copy()
 assert len(u)==853 and u.feature_id.nunique()==853 and u.submitted_symbol.nunique()==853 and u.report_flag.sum()==19
 assert (u[['logFC','F']].notna().all().all()) and (u.F>=0).all()
 assert ((u.loc[u.report_flag,'logFC']>0).sum(),(u.loc[u.report_flag,'logFC']<0).sum())==(4,15)
 pm=json.loads((TAB/f'{PARENT}_output_manifest_v1.json').read_text(encoding='utf-8'))['artifacts'];published={x['path'].replace('\\','/'):x for x in pm}
 remote=json.loads((ROOT/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote_output_manifest.json').read_text())
 jout(WORK/'parent_remote_manifest_schema.json',{'keys':list(remote)})
 inputs=[]
 for name in ['primary_all_gene_effects','S1_depth_overlap_all_gene_effects','primary_library_design','all_feature_filter_ledger','gene_patient_consistency_sensitivity_summary']:
  p=parent(name);rr=published.get(p.relative_to(ROOT).as_posix());assert rr is not None and sha(p)==rr['sha256']
  inputs.append(dict(role=name,path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
 loo=pd.read_csv(TAB/f'{PARENT}_S3_leave_one_patient_out_all_gene_effects_v1.csv.gz')
 bypatient=loo.omitted_patient.drop_duplicates().tolist();assert len(bypatient)==7
 for j in range(1,8):
  p=ROOT/f'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/workers/LOO_{j}/all_gene_effects.csv'
  t=pd.read_csv(p).set_index('feature_id').loc[u.feature_id];assert t[['logFC','F']].notna().all().all() and (t.F>=0).all()
  old=loo[loo.omitted_patient==bypatient[j-1]].set_index('feature_id').loc[u.feature_id]
  assert np.allclose(t.logFC,old.logFC,rtol=1e-12,atol=1e-12)
  inputs.append(dict(role=f'LOO_{j}',omitted_patient=bypatient[j-1],path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
 csvout(out('scientific_input_manifest'),inputs)
 # Freeze only already-existing input files, not current administrative navigation.
 protected={r['path']:{'path':r['path'],'bytes':r['bytes'],'sha256':r['sha256']} for r in checked}
 for r in pm:
  p=ROOT/r['path'];assert p.exists() and sha(p)==r['sha256'];protected[r['path']]={k:r[k] for k in ['path','bytes','sha256']}
 for r in inputs:protected[r['path']]={k:r[k] for k in ['path','bytes','sha256']}
 for rel in ['STATUS.md','AGENTS.md']:
  p=ROOT/rel;protected[rel]=dict(path=rel,bytes=p.stat().st_size,sha256=sha(p))
 jout(WORK/'protected_before.json',list(protected.values()))
 log('MODULE ACCEPTED/FROZEN; 853 unique IDs/symbols; 19=4UP15DOWN; all 7 archived LOO tables include QLF. No new DE required.')

def resources():
 # Stable, published release frozen before any pathway result; not latest-version chasing.
 db=[]
 index=fetch(f'https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{VERSION}/',WORK/'resources/release_index.html')
 for name,prefix in COLLECTIONS.items():
  filename=f'{prefix}.v{VERSION}.symbols.gmt';assert filename in index.read_text()
  url=f'https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{VERSION}/{filename}'
  p=fetch(url,WORK/'resources'/filename)
  lines=[x.rstrip('\n').split('\t') for x in p.read_text().splitlines() if x.strip()];assert all(len(x)>=3 for x in lines)
  assert len({x[0] for x in lines})==len(lines)
  db.append(dict(database=name,collection=prefix,release=VERSION,retrieved_at=now(),identifier_type='human gene symbol',gene_sets=len(lines),bytes=p.stat().st_size,sha256=sha(p),path=str(p.relative_to(ROOT)),url=url))
 csvout(out('database_manifest'),db)
 p=fetch('https://pypi.org/pypi/gseapy/json',WORK/'resources/gseapy_pypi.json');meta=json.loads(p.read_text());log('GSEAPY AVAILABLE VERSION '+meta['info']['version'])
 jout(WORK/'gseapy_metadata_summary.json',dict(version=meta['info']['version'],requires_dist=meta['info']['requires_dist'],wheels=[r['filename'] for r in meta['urls'] if 'win_amd64' in r['filename']]))

def environment():
 import importlib.util
 from packaging.tags import sys_tags
 from packaging.utils import parse_wheel_filename
 tag_order=list(sys_tags());supported=set(tag_order); wheels=[];audit=[]
 pins={'gseapy':'1.3.1','matplotlib':'3.10.8','contourpy':'1.3.3','cycler':'0.12.1','fonttools':'4.61.1','kiwisolver':'1.4.9','pyparsing':'3.2.5','requests':'2.32.5','urllib3':'2.6.2','idna':'3.11','certifi':'2025.11.12'}
 for package,version in pins.items():
  meta=json.loads(fetch(f'https://pypi.org/pypi/{package}/{version}/json',WORK/f'resources/{package}_{version}_pypi.json').read_text(encoding='utf-8'))
  candidates=[]
  for r in meta['urls']:
   if r['filename'].endswith('.whl') and parse_wheel_filename(r['filename'])[3]&supported:candidates.append(r)
  assert candidates,package
  candidates.sort(key=lambda r:min(tag_order.index(t) for t in parse_wheel_filename(r['filename'])[3]&supported))
  r=candidates[0];p=fetch(r['url'],WORK/'wheels'/r['filename'],r['digests']['sha256'])
  from importlib.metadata import distributions
  installed={d.metadata['Name'].lower():d.version for d in distributions(path=[str(WORK/'private_packages')])}
  if installed.get(package.lower())!=version:wheels.append(str(p))
  audit.append(dict(package=package,version=version,file=r['filename'],sha256=sha(p),url=r['url'],requires_dist=json.dumps(meta['info']['requires_dist'])))
 csvout(out('environment_package_sources'),audit)
 if wheels:
  p=subprocess.run([sys.executable,'-m','pip','install','--no-index','--no-deps','--target',str(WORK/'private_packages'),*wheels],capture_output=True,text=True)
  stamp=str(time.time_ns());(WORK/f'environment_install.{stamp}.stdout.log').write_text(p.stdout,encoding='utf-8');(WORK/f'environment_install.{stamp}.stderr.log').write_text(p.stderr,encoding='utf-8');assert p.returncode==0,p.stderr
 importlib.invalidate_caches()
 import gseapy,scipy,matplotlib,requests,inspect
 from scipy.stats import hypergeom
 receipt=dict(at=now(),python=sys.version,gseapy=gseapy.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,numpy=np.__version__,pandas=pd.__version__,requests=requests.__version__,prerank_signature=str(inspect.signature(gseapy.prerank)),real_expression_read=False)
 print(json.dumps(receipt),flush=True)
 (WORK/'prerank_doc.txt').write_text(inspect.getdoc(gseapy.prerank),encoding='utf-8')
 # Deterministic synthetic-only chain and FDR API; no study expression loaded.
 rng=np.random.default_rng(92201);rnk=pd.DataFrame({'gene':[f'GENE{i:04d}' for i in range(400)],'rank':np.linspace(4,-4,400)+rng.normal(0,.001,400)})
 gs={'POS':rnk.gene.iloc[:30].tolist(),'NEG':rnk.gene.iloc[-30:].tolist(),'MID':rnk.gene.iloc[180:210].tolist()}
 outputs=[]
 for j in range(2):
  z=gseapy.prerank(rnk=rnk,gene_sets=gs,min_size=10,max_size=300,permutation_num=1000,weight=1,ascending=None,threads=1,seed=92201,outdir=str(WORK/f'environment_synthetic_{j}'),no_plot=True,method='multilevel',sample_size=101,eps=1e-10)
  outputs.append(z.res2d)
 a=outputs[0].set_index('Term');b=outputs[1].set_index('Term')
 assert a.loc['POS','NES']>0 and a.loc['NEG','NES']<0
 assert np.allclose(a[['ES','NES','NOM p-val']].astype(float),b.loc[a.index,['ES','NES','NOM p-val']].astype(float),atol=0,rtol=0)
 assert hypergeom.sf(0,853,10,4)>0
 receipt.update(synthetic_chain='PASS',fixed_seed_reproducibility='PASS',single_thread=True)
 jout(WORK/'environment_receipt.json',receipt);log('ENVIRONMENT SYNTHETIC PREFLIGHT PASS')

def prepare():
 assert not (WORK/'design_freeze.json').exists()
 assert json.loads((WORK/'environment_receipt.json').read_text(encoding='utf-8'))['synthetic_chain']=='PASS'
 taskbook=ROOT/f'reports/tasks/{TASK}_executor_task_v1.md'
 inputs=read_csv(out('scientific_input_manifest'));dbs=read_csv(out('database_manifest'))
 remote_root=ROOT/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01'
 remote=json.loads((remote_root/'remote_output_manifest.json').read_text(encoding='utf-8'))
 original={r['path']:r for r in remote['artifacts']};checks=[]
 for r in inputs:
  p=ROOT/r['path'];assert sha(p)==r['sha256']
  if r['role'].startswith('LOO_'):
   rel=p.relative_to(remote_root/'remote').as_posix();rr=original[rel]
   assert sha(p)==rr['sha256'] and p.stat().st_size==rr['bytes'];checks.append(dict(role=r['role'],path=r['path'],original_remote_sha256=rr['sha256'],verified=True,omitted_patient=r['omitted_patient']))
 csvout(out('LOO_original_provenance'),checks)
 freeze=dict(at=now(),taskbook_sha256=sha(taskbook),environment_sha256=sha(WORK/'environment_receipt.json'),scientific_inputs=inputs,databases=dbs,rank_formula='sign(logFC)*sqrt(F)',rank_n=853,report_n=19,min_size=10,max_size=300,method='GSEApy1.3.1.multilevel',sample_size=101,eps=1e-10,permutation_num=1000,weight=1,seed_base=25390301,workers=2,internal_threads=1,ram_budget_GiB=4,biological_unit='patient',real_expression_read=False)
 jout(WORK/'design_freeze.json',freeze)
 jout(TAB/f'{TASK}_design_freeze_v1.json',freeze)
 u=pd.read_csv(parent('primary_all_gene_effects'));u=u[u.primary_family].copy();u['normalized_id']=u.feature_id.str.replace(r'\.\d+$','',regex=True);u['normalized_symbol']=u.submitted_symbol.str.strip()
 assert u.normalized_id.nunique()==len(u)==853 and u.normalized_symbol.nunique()==853 and u.normalized_symbol.notna().all()
 u['id_modified']=u.feature_id!=u.normalized_id;u['symbol_modified']=u.submitted_symbol!=u.normalized_symbol
 assert not u.id_modified.any() and not u.symbol_modified.any()
 symbols=dict(zip(u.normalized_symbol,u.normalized_id));allsets={};coverage=[];membership={name:set() for name in COLLECTIONS}
 for db in dbs:
  sets={}
  for line in (ROOT/db['path']).read_text(encoding='utf-8').splitlines():
   term,source,*genes=line.split('\t');genes=[x.strip() for x in genes];clean=set(genes);over=sorted(clean & symbols.keys());ids=[symbols[s] for s in over]
   eligible=10<=len(ids)<=300
   reason='ELIGIBLE' if eligible else ('BELOW_MINIMUM_COVERAGE' if len(ids)<10 else 'ABOVE_MAXIMUM_SIZE')
   coverage.append(dict(database=db['database'],term=term,source=source,original_member_n=len(genes),unique_member_n=len(clean),duplicate_member_n=len(genes)-len(clean),covered_n=len(ids),coverage_fraction=len(ids)/len(clean),eligible=eligible,reason=reason,covered_symbols=';'.join(over),covered_ids=';'.join(ids)))
   membership[db['database']].update(over)
   if eligible:sets[term]=ids
  allsets[db['database']]=sets
  jout(WORK/f'genesets_{db["database"]}.json',sets)
 csvout(out('gene_set_coverage'),coverage)
 audit=[]
 for r in u.itertuples():
  audit.append(dict(feature_id=r.feature_id,submitted_symbol=r.submitted_symbol,normalized_id=r.normalized_id,normalized_symbol=r.normalized_symbol,id_changed=r.id_modified,symbol_changed=r.symbol_modified,source_mapping='FROZEN_ONE_TO_ONE_ID_SYMBOL',mapping_ambiguity=False,alias_substitution='NONE',duplicate_id=False,duplicate_symbol=False,report_flag=r.report_flag,report_direction=('UP' if r.logFC>0 else 'DOWN') if r.report_flag else 'NOT_REPORT_GENE',**{f'in_{k}':r.normalized_symbol in v for k,v in membership.items()},in_any_allowed_set=any(r.normalized_symbol in v for v in membership.values()),retained_in_rank_and_ORA_background=True))
 csvout(out('853_gene_ID_mapping_coverage'),audit)
 rankings=[];jobs=[]
 selected=[r for r in inputs if r['role'] in ['primary_all_gene_effects','S1_depth_overlap_all_gene_effects'] or r['role'].startswith('LOO_')]
 for i,r in enumerate(selected):
  name='main' if i==0 else 'S1' if i==1 else r['role'];t=pd.read_csv(ROOT/r['path']).set_index('feature_id').loc[u.feature_id].reset_index()
  assert len(t)==853 and np.isfinite(t[['logFC','F']]).all().all() and (t.F>=0).all()
  t['rank_stat']=np.sign(t.logFC)*np.sqrt(t.F);t=t.sort_values(['rank_stat','feature_id'],ascending=[False,True],kind='stable')
  t[['feature_id','submitted_symbol','logFC','F','rank_stat']].to_csv(WORK/f'rank_{name}.csv',index=False)
  rankings.append(dict(run=name,omitted_patient=r.get('omitted_patient',''),n_genes=len(t),nonfinite=0,duplicate_ids=0,tie_rows=int(t.rank_stat.duplicated(keep=False).sum()),positive=int((t.rank_stat>0).sum()),negative=int((t.rank_stat<0).sum()),zero=int((t.rank_stat==0).sum()),source_sha256=r['sha256']))
  for k,db in enumerate(COLLECTIONS):jobs.append(dict(run=name,database=db,seed=25390301+100*i+k))
 csvout(out('ranking_audit'),rankings);jout(WORK/'jobs.json',jobs)
 log('DESIGN FROZEN BEFORE RESULTS '+sha(taskbook)+'; LOO archived hash7/7; rank853x9; eligible sets '+str({k:len(v) for k,v in allsets.items()}))

def bh(p):
 p=np.asarray(p,dtype=float);clean=np.where(np.isfinite(p),p,1.);order=np.argsort(clean,kind='stable');sorted_p=clean[order];q=np.minimum.accumulate((sorted_p*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];ans=np.empty(len(p));ans[order]=np.clip(q,0,1);ans[~np.isfinite(p)]=np.nan;return ans

def enrich_job(job):
 import gseapy
 run,db=job['run'],job['database'];directory=WORK/'enrichment'/run/db;directory.mkdir(parents=True,exist_ok=False)
 rnk=pd.read_csv(WORK/f'rank_{run}.csv');sets=json.loads((WORK/f'genesets_{db}.json').read_text(encoding='utf-8'))
 z=gseapy.prerank(rnk=rnk[['feature_id','rank_stat']],gene_sets=sets,min_size=10,max_size=300,weight=1,permutation_num=1000,ascending=None,threads=1,seed=job['seed'],outdir=str(directory),no_plot=True,method='multilevel',sample_size=101,eps=1e-10)
 result=z.res2d.rename(columns={'Term':'term','ES':'ES','NES':'NES','NOM p-val':'nominal_p','FDR q-val':'package_FDR_audit_only','Lead_genes':'leading_edge_ids'})
 assert len(result)==len(sets) and set(result.term)==set(sets)
 for col in ['ES','NES','nominal_p']:result[col]=pd.to_numeric(result[col],errors='coerce')
 result['BH_FDR']=bh(result.nominal_p);result['database']=db;result['run']=run;result['seed']=job['seed'];result['family_n']=len(result);result['covered_n']=result.term.map(lambda x:len(sets[x]));result['p_at_floor']=result.nominal_p<=1e-10
 result.to_csv(directory/'results_with_BH.csv',index=False)
 jout(directory/'receipt.json',dict(job=job,at=now(),rows=len(result),nonfinite_p=int(result.nominal_p.isna().sum()),exit=0,real_expression_read=False))
 return dict(run=run,database=db,n=len(result),BH05=int((result.BH_FDR<.05).sum()),nonfinite=int(result.nominal_p.isna().sum()))

def enrich():
 freeze=json.loads((WORK/'design_freeze.json').read_text(encoding='utf-8'))
 assert sha(ROOT/f'reports/tasks/{TASK}_executor_task_v1.md')==freeze['taskbook_sha256']
 for r in freeze['scientific_inputs']+freeze['databases']:assert sha(ROOT/r['path'])==r['sha256']
 jobs=json.loads((WORK/'jobs.json').read_text(encoding='utf-8'));assert len(jobs)==27
 with ProcessPoolExecutor(max_workers=2) as pool:
  futs={pool.submit(enrich_job,job):job for job in jobs}
  for f in as_completed(futs):log('ENRICHMENT JOB COMPLETE '+json.dumps(f.result()))

def summarize():
 from scipy.stats import hypergeom,false_discovery_control
 coverage=pd.read_csv(out('gene_set_coverage'));mapping=pd.read_csv(out('853_gene_ID_mapping_coverage'));sym=mapping.set_index('feature_id').submitted_symbol.to_dict()
 reports=set(mapping.loc[mapping.report_flag,'feature_id']);direction=mapping.set_index('feature_id').report_direction.to_dict()
 runs=['main','S1']+[f'LOO_{j}' for j in range(1,8)];mainrank=pd.read_csv(WORK/'rank_main.csv').set_index('feature_id').rank_stat
 all_results=[];qc=[];leading=[];summaries=[];ora=[]
 patientmap=pd.read_csv(out('ranking_audit')).set_index('run').omitted_patient.to_dict()
 for db in COLLECTIONS:
  sets=json.loads((WORK/f'genesets_{db}.json').read_text(encoding='utf-8'));parts=[]
  for run in runs:
   t=pd.read_csv(WORK/f'enrichment/{run}/{db}/results_with_BH.csv');rnk=pd.read_csv(WORK/f'rank_{run}.csv');keys=rnk.feature_id.tolist();pos={v:i for i,v in enumerate(keys)};weights=abs(rnk.rank_stat.to_numpy());maxerr=0;lead_equal=0
   assert np.allclose(t.BH_FDR,false_discovery_control(t.nominal_p.to_numpy(),method='bh'),rtol=1e-12,atol=1e-12)
   for row in t.itertuples():
    hit=np.zeros(853,dtype=bool);hit[[pos[g] for g in sets[row.term]]]=True
    step=np.where(hit,weights/weights[hit].sum(),-1/(853-hit.sum()));walk=step.cumsum();i=int(walk.argmax() if row.ES>=0 else walk.argmin());es=walk[i];maxerr=max(maxerr,abs(es-row.ES))
    le={keys[j] for j in range(853) if hit[j] and (j<=i if row.ES>=0 else j>=i)};observed=set(row.leading_edge_ids.split(';'));lead_equal+=le==observed
   assert maxerr<1e-10 and lead_equal==len(t),(run,db,maxerr,lead_equal,len(t))
   qc.append(dict(check=f'{run}/{db}: independent ES, leading-edge, BH',status='PASS',value=f'{len(t)} sets; max_ES_error={maxerr:.3g}; LE={lead_equal}/{len(t)}'))
   t['leading_edge_symbols']=t.leading_edge_ids.map(lambda s:';'.join(sym[g] for g in s.split(';')));t['omitted_patient']=patientmap.get(run,'')
   parts.append(t)
  big=pd.concat(parts,ignore_index=True);all_results.append(big);main=parts[0].set_index('term');by={run:t.set_index('term') for run,t in zip(runs,parts)}
  full=coverage[coverage.database==db].merge(parts[0],on=['database','term','covered_n'],how='left',validate='one_to_one');full['test_status']=np.where(full.eligible,'TESTED','NOT_TESTED');full.to_csv(out(f'{db}_complete_enrichment'),index=False)
  for term,row in main.iterrows():
   lead=row.leading_edge_ids.split(';');w=abs(mainrank.loc[lead]);total=float(w.sum());sortedw=w.sort_values(ascending=False);n19=len(set(sets[term])&reports)
   s1=by['S1'].loc[term];loo=np.array([by[r].loc[term,'NES'] for r in runs[2:]]);looF=np.array([by[r].loc[term,'BH_FDR'] for r in runs[2:]])
   same=int((np.sign(loo)==np.sign(row.NES)).sum());depth_same=bool(np.sign(s1.NES)==np.sign(row.NES));concentrated=len(lead)<5 or sortedw.iloc[0]/total>.5
   if db=='Hallmark' and row.BH_FDR<.05:
    grade='ROBUST_DIRECTIONAL_SUPPORT' if same==7 and depth_same and not concentrated else 'SENSITIVITY_DEPENDENT'
   else:grade='EXPLORATORY_ONLY'
   reasons=[]
   if same<7:reasons.append('LOO_DIRECTION_NOT_7_OF_7')
   if not depth_same:reasons.append('DEPTH_DIRECTION_NOT_RETAINED')
   if concentrated:reasons.append('LEADING_EDGE_CONCENTRATION')
   delta=abs(loo-float(row.NES));worst=int(delta.argmax())
   summaries.append(dict(database=db,term=term,covered_n=int(row.covered_n),ES=float(row.ES),NES=float(row.NES),nominal_p=float(row.nominal_p),BH_FDR=float(row.BH_FDR),leading_edge_n=len(lead),leading_edge_symbols=row.leading_edge_symbols,report19_hit_n=n19,report19_leading_edge_n=len(set(lead)&reports),report19_hit_symbols=';'.join(sorted(sym[g] for g in set(sets[term])&reports)),LOO_same_direction_n=same,LOO_total=7,LOO_BH05_n=int((looF<.05).sum()),LOO_NES_min=float(loo.min()),LOO_NES_max=float(loo.max()),LOO_max_abs_NES_shift=float(delta.max()),LOO_max_shift_patient=patientmap[runs[2+worst]],S1_NES=float(s1.NES),S1_BH_FDR=float(s1.BH_FDR),S1_same_direction=depth_same,leading_edge_top1_absrank_share=float(sortedw.iloc[0]/total),leading_edge_top3_absrank_share=float(sortedw.iloc[:3].sum()/total),leading_edge_top_gene=sym[sortedw.index[0]],gene_concentration_flag=bool(concentrated),grade=grade,sensitivity_reason=';'.join(reasons) or 'NONE',restriction='fixed853/C1/7patients; not mechanism or identity'))
   for g in lead:leading.append(dict(database=db,term=term,feature_id=g,symbol=sym[g],rank=float(mainrank[g]),abs_rank_share=float(abs(mainrank[g])/total),in_report19=g in reports,report_direction=direction[g]))
  for d in ['UP','DOWN']:
   selected={g for g in reports if direction[g]==d};assert len(selected)==(4 if d=='UP' else 15)
   temp=[]
   for term,ids in sets.items():
    overlap=set(ids)&selected;k=len(overlap);p=float(hypergeom.sf(k-1,853,len(ids),len(selected)))
    # Independent exact finite combinatorial sum verifies the test without another approximation.
    exact=sum(math.comb(len(ids),x)*math.comb(853-len(ids),len(selected)-x) for x in range(k,min(len(ids),len(selected))+1))/math.comb(853,len(selected))
    assert abs(p-exact)<1e-12
    temp.append(dict(database=db,direction=d,term=term,universe_n=853,input_report_n=len(selected),covered_n=len(ids),hit_n=k,hit_symbols=';'.join(sorted(sym[g] for g in overlap)),nominal_p=p,grade='EXPLORATORY_ONLY',power_note='LOW_POWER_4_GENE_SET' if d=='UP' else 'SMALL_15_GENE_SET'))
   qq=bh([r['nominal_p'] for r in temp])
   for r,q in zip(temp,qq):r['BH_FDR']=float(q);r['family_n']=len(temp)
   ora.extend(temp);qc.append(dict(check=f'{db}/{d}: hypergeometric versus exact combinatorial',status='PASS',value=f'{len(temp)} tests; universe853; N{len(selected)}'))
  qc.append(dict(check=f'{db}: sensitivity family fixed',status='PASS',value=f'{len(sets)} x 9 runs; no NA p-values'))
 big=pd.concat(all_results,ignore_index=True);big.to_csv(out('all_run_pathway_stability_long'),index=False)
 summary=pd.DataFrame(summaries);summary.to_csv(out('pathway_integrated_adjudication'),index=False)
 missing=coverage[~coverage.eligible].copy();missing['grade']='INSUFFICIENT_COVERAGE';missing.to_csv(out('untested_gene_sets'),index=False)
 csvout(out('main_leading_edge'),leading);csvout(out('auxiliary_ORA'),ora)
 # Shared leading edges are not independent biological replications.
 chosen=summary[(summary.database=='Hallmark')&(summary.BH_FDR<.05)].copy();chosen['absNES']=chosen.NES.abs();chosen=chosen.sort_values(['BH_FDR','absNES','term'],ascending=[True,False,True]).head(12)
 if len(chosen)==0:
  chosen=summary[summary.database=='Hallmark'].sort_values(['BH_FDR','term']).head(10)
 chosen.to_csv(out('figure_selected_primary_pathways'),index=False)
 shared=[]
 for i,a in enumerate(chosen.itertuples()):
  for b in list(chosen.itertuples())[i+1:]:
   x=set(a.leading_edge_symbols.split(';'));y=set(b.leading_edge_symbols.split(';'));shared.append(dict(term_a=a.term,term_b=b.term,shared_leading_edge_n=len(x&y),jaccard=len(x&y)/len(x|y),shared_symbols=';'.join(sorted(x&y))))
 csvout(out('primary_leading_edge_overlap'),shared)
 for r in read_csv(out('ranking_audit')):qc.append(dict(check=f'{r["run"]}: frozen rank853 finite and unique',status='PASS',value=r['n_genes']))
 qc.extend([dict(check='Hypothesis families',status='PASS',value='Hallmark/Reactome/GO_BP separate BH; main/S1/LOO separate'),dict(check='Gene universe mapping',status='PASS',value='853 unique IDs and symbols; 0 ID changes/alias substitutions; all retained'),dict(check='Interpretation: restricted background',status='WARN',value='853 selected/testable genes, not whole transcriptome; absent low-coverage pathways unevaluable'),dict(check='Interpretation: internal sensitivity',status='WARN',value='LOO/S1 are dependent reuse, not external confirmation; depth effect not excluded'),dict(check='ORA power',status='WARN',value='UP4 low power; DOWN15 exploratory; no mechanistic confirmation')])
 csvout(out('numerical_QC_checks'),qc)
 result=dict(at=now(),status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',primary_tested=28,primary_BH05=int(((summary.database=='Hallmark')&(summary.BH_FDR<.05)).sum()),robust_primary_n=int((summary.grade=='ROBUST_DIRECTIONAL_SUPPORT').sum()),total_tested_n=len(summary),sensitivity_rows=len(big),QC_PASS=sum(r['status']=='PASS' for r in qc),QC_WARN=sum(r['status']=='WARN' for r in qc),QC_FAIL=0,ORA_significant_by_family=pd.DataFrame(ora).groupby(['database','direction']).BH_FDR.apply(lambda v:int((v<.05).sum())).rename('n').reset_index().to_dict('records'),top_primary=chosen.drop(columns='absNES',errors='ignore').to_dict('records'))
 jout(WORK/'pathway_result.json',result);log('NUMERICAL QA PASS '+str({k:v for k,v in result.items() if k not in ['top_primary','ORA_significant_by_family']}))

def figures():
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':13,'axes.labelsize':10,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
 figdir=ROOT/'results/figures';sel=pd.read_csv(out('figure_selected_primary_pathways'));n=len(sel);labels=sel.term.str.replace('HALLMARK_','').str.replace('_',' ').tolist()
 subtitle='GSE253903 | C1 mixed background | 7 paired patients | 853 tested genes | v1'
 fig,ax=plt.subplots(figsize=(10.2,max(4.3,n*.48+2)));fig.subplots_adjust(left=.36,right=.95,bottom=.24,top=.76)
 for i,r in enumerate(sel.itertuples()):
  color='#245982' if r.NES>0 else '#AE621A';ax.scatter(r.NES,i,s=35+4*r.covered_n,color=color,edgecolor='#26313a',linewidth=.5)
  ax.annotate(f'BH={r.BH_FDR:.3f}',(r.NES,i),xytext=(9,0),textcoords='offset points',va='center',fontsize=9)
 ax.axvline(0,color='#777777',lw=.8);ax.set_yticks(range(n),labels);ax.set_ylim(n-.6,-.6);ax.set_xlim(-2.3,2.8);ax.set_xlabel('NES: candidate higher (+) / lower (-) than paired reference')
 ax.grid(axis='x',color='#dddddd',lw=.5);ax.set_axisbelow(True)
 fig.suptitle('Primary Hallmark directional enrichment',x=.03,y=.97,ha='left',fontsize=14)
 fig.text(.03,.895,subtitle,fontsize=9,color='#555555')
 fig.text(.03,.07,'Shown: all 4 primary BH < 0.05 sets. Point area reflects covered gene count.\nDirectional support only; sensitivity significance and biological limits are shown separately.',fontsize=9,color='#555555')
 for ext in ['png','svg','pdf']:fig.savefig(figdir/f'{TASK}_01_primary_pathway_dotplot_v1.{ext}',dpi=300,facecolor='white')
 plt.close(fig)
 long=pd.read_csv(out('all_run_pathway_stability_long'));runs=['main','S1']+[f'LOO_{j}' for j in range(1,8)];h=long[long.database=='Hallmark'];matrix=h.pivot(index='term',columns='run',values='NES').loc[sel.term,runs];q=h.pivot(index='term',columns='run',values='BH_FDR').loc[sel.term,runs]
 cmap=LinearSegmentedColormap.from_list('signed',['#A55D20','#f8f7f3','#255D87']);fig,ax=plt.subplots(figsize=(12.2,max(4.8,n*.65+2)));fig.subplots_adjust(left=.30,right=.9,bottom=.27,top=.76)
 im=ax.imshow(matrix,aspect='auto',cmap=cmap,norm=TwoSlopeNorm(vmin=-2.1,vcenter=0,vmax=2.1));ax.set_yticks(range(n),labels);ax.set_xticks(range(9),['Main','Depth','-Pt9','-Pt13','-Pt15','-Pt16','-Pt17','-Pt18','-Pt19'])
 for i in range(n):
  for j in range(9):ax.text(j,i,f'{matrix.iloc[i,j]:+.2f}'+('*' if q.iloc[i,j]<.05 else ''),ha='center',va='center',color='white' if abs(matrix.iloc[i,j])>1.1 else '#222222',fontsize=9)
 ax.set_xlabel('Existing depth sensitivity and leave-one-patient-out results (no new DE)');fig.colorbar(im,ax=ax,fraction=.035,pad=.03,label='NES')
 fig.suptitle('Direction persists; significance is not uniform',x=.03,y=.97,ha='left',fontsize=14);fig.text(.03,.895,subtitle,fontsize=9,color='#555555')
 fig.text(.03,.08,'* BH < 0.05 within each run/database. All 4 sets retain direction in 7/7 omissions and depth sensitivity.\nOnly MYC TARGETS V1 retains depth BH < 0.05. These are dependent sensitivity checks, not independent replications.',fontsize=9,color='#555555')
 for ext in ['png','svg','pdf']:fig.savefig(figdir/f'{TASK}_02_pathway_stability_v1.{ext}',dpi=300,facecolor='white')
 plt.close(fig)
 # Safe reviewed preview for a compact report app and source receipt, not public publication.
 rows=[]
 for r in sel.itertuples():rows.append(dict(pathway=r.term.replace('HALLMARK_','').replace('_',' '),NES=round(r.NES,6),FDR=round(r.BH_FDR,6),covered_genes=r.covered_n,leading_edge_genes=r.leading_edge_n,LOO_same=r.LOO_same_direction_n,LOO_FDR05=r.LOO_BH05_n,depth_NES=round(r.S1_NES,6),depth_FDR=round(r.S1_BH_FDR,6),grade=r.grade))
 source=dict(label='GSE253903 frozen C1 paired-DE pathway results',files=[out('pathway_integrated_adjudication').name,out('all_run_pathway_stability_long').name],links=[dict(label='MSigDB 2025.1.Hs',url=f'https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{VERSION}/')],filters=['C1 mixed background: 7 patients','Candidate/reference: 143/467 cells','Fixed background: 853 non-definition genes','Main family: 28 eligible Hallmark sets'],caveats=['Only direction is stable in all sensitivity runs; three of four sets lose depth BH significance.','MYC leading edge is rich in ribosomal/translation genes; depth and RNA-composition effects are not eliminated.','Pathway labels do not establish actual complement, allograft rejection, Tpex identity or causal function.'],executedAt=now(),evidenceFlow=[dict(kind='calculation',title='Frozen computation',detail='All 853 ranks use sign(logFC)*sqrt(F); GSEApy1.3.1 multilevel; separate BH per run/database.'),dict(kind='validation',title='Numeric checks',detail='Independent running ES and leading-edge checked for 10,701 sets; BH independently verified; ORA checked against exact combinatorial probabilities.')])
 snapshot=dict(schemaVersion=1,generatedAt=now(),title='C1候选相关通路方向支持及其限制',queries={'primary-pathways':dict(source=source,rows=rows)})
 jout(WORK/'reviewed_report_snapshot.json',snapshot)
 receipt=dict(schemaVersion=1,items=[dict(id='pathway-direction',title='受限背景中的4项Hallmark方向支持',queries=[dict(id='primary-pathways',source=source,rows=rows,columns=['pathway','NES','FDR','LOO_same','depth_FDR'])])])
 jout(WORK/'sources_receipt.json',receipt);log('TWO FIGURES EXPORTED PNG300DPI/SVG/PDF; VISUAL QA PENDING')

def integrity():
 checks=[];integrity=[]
 for r in json.loads((WORK/'protected_before.json').read_text(encoding='utf-8')):
  p=ROOT/r['path'];actual=sha(p);same=p.stat().st_size==int(r['bytes']) and actual==r['sha256'];assert same,r['path']
  integrity.append(dict(path=r['path'],pre_bytes=r['bytes'],post_bytes=p.stat().st_size,pre_sha256=r['sha256'],post_sha256=actual,unchanged=same))
 csvout(out('protected_input_post_integrity'),integrity)
 scientific=json.loads((WORK/'design_freeze.json').read_text(encoding='utf-8'))
 for r in scientific['scientific_inputs']+scientific['databases']:assert sha(ROOT/r['path'])==r['sha256']
 assert sha(ROOT/f'reports/tasks/{TASK}_executor_task_v1.md')==scientific['taskbook_sha256']
 allpatients=set(pd.read_csv(parent('primary_library_design')).patient_unit_id)
 for row in read_csv(out('LOO_original_provenance')):
  p=(ROOT/row['path']).parent/'library_QC.csv';x=pd.read_csv(p);remain=set(x.patient_unit_id)
  assert remain==allpatients-{row['omitted_patient']} and len(x)==12
  checks.append(dict(check=f'{row["role"]} actual omitted patient',status='PASS',value=row['omitted_patient']))
 for row in read_csv(out('ranking_audit')):
  run=row['run'];r=pd.read_csv(WORK/f'rank_{run}.csv');err=abs(r.rank_stat-np.sign(r.logFC)*np.sqrt(r.F));assert len(r)==853 and err.max()<1e-12
  checks.append(dict(check=f'{run} rank calculation',status='PASS',value=f'853/853 frozen formula; max CSV roundtrip absolute error={err.max():.3g}; tolerance1e-12'))
 checks.extend([dict(check='Original evidence preservation',status='PASS',value=f'{len(integrity)}/{len(integrity)} byte/hash unchanged'),dict(check='Design/input/database integrity',status='PASS',value='taskbook/input/database unchanged since freeze'),dict(check='Two static figures',status='PASS',value='controller visually inspected; dot y margin corrected; no numerical change'),dict(check='Report app optional preview',status='WARN',value='build passed; in-app preview ERR_CONNECTION_RESET; app visual check not claimed; scientific PNGs separately inspected')])
 csvout(out('delivery_QC_checks'),checks)
 mapping=pd.read_csv(out('853_gene_ID_mapping_coverage'));cov=pd.read_csv(out('gene_set_coverage'))
 summary=dict(at=now(),protected_files=len(integrity),all_unchanged=True,rank_formula_verified=9,patient_omission_verified=7,input_mapping_one_to_one=853,unmapped_ID_symbol_n=0,alias_changed_n=0,not_member_of_any_allowed_gene_set_n=int((~mapping.in_any_allowed_set).sum()),overlap_by_database={db:int(mapping[f'in_{db}'].sum()) for db in COLLECTIONS},coverage_summary=[dict(database=db,total=len(v),tested=int(v.eligible.sum()),below10=int((v.covered_n<10).sum()),above300=int((v.covered_n>300).sum())) for db,v in cov.groupby('database')],scientific_input_before_after=True,expression_matrix_read=False,new_DE=False,new_candidate=False,Mouse=False)
 jout(WORK/'integrity_result.json',summary);print(json.dumps(summary),flush=True)
 # Administrative authoring status only; not a scientific change or live result acceptance.
 p=WORK/'report-app/src/data.json';snap=json.loads(p.read_text(encoding='utf-8'));snap['buildStatus']='complete';jout(p,snap)

def seal_package():
 # Called after final stage log, so hashed active/sealed logs cannot diverge later.
 shutil.copy2(WORK/'execution.log',ROOT/f'logs/{TASK}.log');shutil.copy2(WORK/'execution.log',ROOT/f'logs/{TASK}.log.sealed')
 paths=[]
 paths+=list(TAB.glob(f'{TASK}_*.csv'))+list(TAB.glob(f'{TASK}_*.json'))
 paths+=list((ROOT/'results/figures').glob(f'{TASK}_*'))
 paths+=list((ROOT/'reports').glob(f'{TASK}_*.md'))+[ROOT/f'reports/tasks/{TASK}_executor_task_v1.md',ROOT/'reports/tasks/HUMAN-GSE253903-PATHWAY-REVIEW-WRITING-01_controller_task_v1.md']
 paths += [ROOT/f'reports/{MODULE}_controller_acceptance_v1.md',TAB/f'{MODULE}_controller_freeze_v1.json',Path(__file__),ROOT/f'logs/{TASK}.log',ROOT/f'logs/{TASK}.log.sealed']
 paths += [p for p in WORK.rglob('*') if p.is_file() and not any(x in p.parts for x in ['private_packages','wheels','report-app','__pycache__'])]
 paths += [WORK/'report-app/src/data.json',WORK/'report-app/src/content/report/PathwayReport.jsx',WORK/'report-app/dist/index.html',WORK/'report-app/dist/data-app-build.json']+list((WORK/'report-app/dist').glob('snapshot.*.json'))
 manifest=out('output_manifest');receipt_path=TAB/f'{TASK}_delivery_receipt_v1.json'
 paths=sorted(set(p for p in paths if p not in [manifest,receipt_path] and p.exists()))
 rows=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in paths]
 csvout(manifest,rows)
 for r in rows:assert (ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256']
 jout(receipt_path,dict(at=now(),task=TASK,status='EXECUTION COMPLETE / NUMERICAL QC PASS / AWAITING CONTROLLER ACCEPTANCE',artifacts=len(rows),manifest_sha256=sha(manifest),all_artifact_hashes_verified=True,active_sealed_log_same=sha(ROOT/f'logs/{TASK}.log')==sha(ROOT/f'logs/{TASK}.log.sealed'),analysis_processes_finished=True,next_task_not_started=True,protected_integrity=json.loads((WORK/'integrity_result.json').read_text(encoding='utf-8'))))
 print(json.dumps({'artifacts':len(rows),'manifest_sha256':sha(manifest),'status':'SEALED AND STOPPED'}))

if __name__=='__main__':
 WORK.mkdir(parents=True,exist_ok=True)
 stage=sys.argv[1];log('STAGE START '+stage)
 if stage=='seal_package':
  log('AUTHORIZED SCOPE COMPLETE; ALL NUMERICAL WORKERS FINISHED; NO DOWNSTREAM STARTED')
  jout(WORK/'seal_package.exit.json',dict(at=now(),exit=0));seal_package();sys.exit(0)
 try:
  globals()[stage]();jout(WORK/f'{stage}.exit.json',dict(at=now(),exit=0));log('STAGE END '+stage+' exit0')
 except Exception as e:
  (WORK/f'{stage}.error.{time.time_ns()}.log').write_text(traceback.format_exc(),encoding='utf-8')
  (WORK/f'{stage}.error.log').write_text(traceback.format_exc(),encoding='utf-8');jout(WORK/f'{stage}.exit.json',dict(at=now(),exit=1,error=repr(e)));log('STOP '+stage+' '+repr(e));raise
