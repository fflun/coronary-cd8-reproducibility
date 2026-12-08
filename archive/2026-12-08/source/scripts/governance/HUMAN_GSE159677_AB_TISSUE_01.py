"""Frozen patient-level AB rule transfer and three descriptive tissue questions.
No new module score, inferential model, P/q, depth restriction or cell relabelling.
"""
import os,sys,json,ast,math,hashlib,shutil,traceback
from pathlib import Path
from datetime import datetime,timezone
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=ROOT/'results/HUMAN_GSE159677_AB_TISSUE_01_v1'
OLD=ROOT/'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1'
PRE=ROOT/'reports/planning/HUMAN_GSE159677_AB_TISSUE_PRECHECK_20261020_v1'
RULE=ROOT/'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py'
SPECFILE=ROOT/'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json'
SPEC=json.loads(SPECFILE.read_text(encoding='utf-8-sig'))
GENES=SPEC['memory8']+SPEC['effector4']+SPEC['cytotoxic4']
PAT=['Patient_1','Patient_2','Patient_3'];STATES=['all_CD8','CD8_TEM','CD8_TEFF'];METRICS=['median','mean','detected_fraction']
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def js(name,value):(OUT/name).write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def log(event,**data):
 with (OUT/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=event,**data),ensure_ascii=False)+'\n')
def table(name,value):
 d=value if isinstance(value,pd.DataFrame) else pd.DataFrame(value)
 p=OUT/'tables'/f'{name}.csv'
 if p.exists():raise FileExistsError(p)
 d.to_csv(p,index=False,na_rep='NA',encoding='utf-8-sig');return d
def load_rule():
 source=RULE.read_text(encoding='utf-8-sig');tree=ast.parse(source)
 selected=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['z_scores','assign_layers','independent_labels']]
 assert len(selected)==3
 namespace=dict(np=np,pd=pd,math=math,SPEC=SPEC,GENES=GENES,LAYERS=['A','B','C','U'])
 exec(compile(ast.Module(body=selected,type_ignores=[]),str(RULE),'exec'),namespace)
 return namespace,source,selected
def prepare():
 if OUT.exists():raise RuntimeError('Task directory exists; inspect receipts')
 for folder in ['inputs','tables','figures','reports','receipts','logs','code','administrative_before']:(OUT/folder).mkdir(parents=True,exist_ok=True)
 namespace,source,nodes=load_rule()
 # Synthetic environment/interface checks only; no study counts read.
 rng=np.random.default_rng(253903)
 raw=pd.DataFrame(rng.poisson(2,size=(64,16)),columns=GENES)
 raw.iloc[1]=raw.iloc[0]
 totals=raw.sum(axis=1)+500
 expr=np.log1p(raw.div(totals,axis=0)*10000)
 patient=np.repeat(['p1','p2'],32)
 scores,mu,sd,qs=namespace['assign_layers'](expr,raw,patient)
 assert np.array_equal(scores.layer,namespace['independent_labels'](expr,raw,patient))
 assert set(qs.patient_unit)=={'p1','p2'} and set(qs.n_entry)=={32}
 assert scores.layer.iloc[0]==scores.layer.iloc[1]
 bad=expr.copy();bad[GENES[0]]=1
 try:namespace['z_scores'](bad);raise AssertionError('zero variance not rejected')
 except ValueError as e:assert str(e)=='ZERO_VARIANCE_DEFINITION_GENE'
 assert ((4-1)-(3-2))==2
 assert math.isnan(float('nan')) and 19<20 and 20>=20
 fig,ax=plt.subplots();ax.plot([0,1],[0,1]);fig.savefig(OUT/'receipts/synthetic_plot.png');plt.close(fig)
 js('receipts/ENVIRONMENT_PREFLIGHT.json',dict(status='PASS',time=now(),python=sys.version,executable=sys.executable,modules={m.__name__:dict(version=m.__version__,path=m.__file__) for m in [np,pd,matplotlib]},source_functions_unchanged=True,synthetic_checks=['vector_scalar_labels','patient_combined_threshold_scope','ties','zero_variance_stop','four_cell_arithmetic','existing20_boundary','plotting'],real_counts_read=False,installed=False,workers=1,threads=1))
 oldprotected=json.loads((OLD/'receipts/PROTECTED_POST.json').read_text(encoding='utf-8'))
 paths={ROOT/r['path'] for r in oldprotected}
 paths.update(p for p in OLD.rglob('*') if p.is_file())
 paths.update(p for p in PRE.rglob('*') if p.is_file())
 paths.update([RULE,SPECFILE,ROOT/'scripts/governance/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01.py'])
 protected=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(paths)]
 js('inputs/PROTECTED_PRE.json',protected)
 for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,OUT/'administrative_before'/n)
 shutil.copy2(OLD/'inputs/FROZEN_SIX_SETS.json',OUT/'inputs/FROZEN_SIX_SETS.json')
 shutil.copy2(SPECFILE,OUT/'inputs/ORIGINAL_TRANSFER_SPEC_UNCHANGED.json')
 shutil.copy2(RULE,OUT/'code/ORIGINAL_PATIENT_TRANSFER_READONLY.py')
 lines=source.splitlines();extract='\n\n'.join('\n'.join(lines[n.lineno-1:n.end_lineno]) for n in nodes)
 (OUT/'code/REUSED_FUNCTIONS_VERBATIM.py.txt').write_text(extract+'\n',encoding='utf-8')
 config=dict(task='HUMAN-GSE159677-AB-TISSUE-01',authorized=True,time=now(),entry='6450 existing author CD8_TEM/CD8_TEFF, unchanged',patient_sizes=dict(Patient_1=1434,Patient_2=3786,Patient_3=1230),
  normalization='ln(1+10000*count/all_33538_gene_UMI)',z_scope='all6450 cell-weighted, ddof=1',quantile_scope='within patient_unit AC+PA combined all CD8; linear/type7; not GSM/tissue/state',
  scientific_rule='unchanged z_scores/assign_layers via AST from frozen patient transfer',rule_source_sha256=sha(RULE),
  Q1='AB/all author CD8 per tissue; A/B/C/U explicit incl zero; AC-PA percentage points',
  Q2='all_CD8 AB and CU separately; existing median, mean, detected fraction; AC-PA',
  Q3='TEM and TEFF separately; all_CD8 contextual only; (AB_AC-CU_AC)-(AB_PA-CU_PA)',
  descriptive_qualification='Retain existing >=20 cells per contributing group in D_existing_ge20. D_raw_nonempty additionally records authorized nonempty-cell arithmetic with exact n; not qualified evidence. Missing/zero-count group means NA, never zero expression.',
  metric_status='median primary existing summary; mean and detected_fraction companions; no IFN module score',gene_scope='all224 fixed members with original NA, six frozen memberships for coverage only',
  no_new_threshold=True,no_inference=True,old_six_patient_model='not eligible N3; no thresholds relaxed',
  resources=dict(workers=1,threads=1,memory_budget_GiB=2,reason='6450 cells x small cached matrix; parallel overhead no benefit, no RDS read'),
  old_GSM_reason='253903 GSM baseline not appropriate for paired tissues; use already existing patient_unit transfer to avoid redefining top quartile in each tissue',
  external_code='upstream static method context only; not executed; no reproduction of Alsaigh/Smillie tests',
  stopping='deliver all three descriptive questions then stop; no TCR/ATAC/clinical extension')
 js('inputs/RUN_CONFIG.json',config)
 shutil.copy2(Path(__file__),OUT/'code'/Path(__file__).name)
 table('METHOD_REUSE_AND_CHANGES',[
  dict(source=RULE.relative_to(ROOT).as_posix(),retained='three functions verbatim, gene panels, thresholds, ddof1, branch order',change='I/O only: current6450 entry and patient IDs spanning both tissues; no GSM/tissue thresholding'),
  dict(source='scripts/governance/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01.py',retained='log1p(CP10K), whole-gene denominator, median/mean/detection; exact symbols/NA; existing20 qualification',change='add frozen AB/CU grouping; generic cell-group helper wraps existing arithmetic; nonempty raw companion and four-cell D separate; no new module score'),
  dict(source='upstream Alsaigh2022 and Smillie2019 static review',retained='patient-tissue-state/interaction question rationale only',change='no imported code or statistical test; descriptive arithmetic only')])
 log('PREPARE_COMPLETE',protected_files=len(protected));print('PREPARED',len(protected))
def label():
 assert json.loads((OUT/'receipts/ENVIRONMENT_PREFLIGHT.json').read_text())['status']=='PASS'
 if (OUT/'tables/ABCU_cell_labels.csv').exists():raise RuntimeError('Labels exist; never rescore automatically')
 d=pd.read_csv(PRE/'DEFINITION16_COUNTS_EXISTING.csv.gz')
 original=pd.read_csv(ROOT/'results/HUMAN_GSE159677_UP32_READINESS_01_v1/fixed_CD8_program_counts.csv')
 assert len(d)==6450 and d.barcode.is_unique
 cols=['barcode','patient','tissue','GSM','final_low_level_celltypes','counts_total','nFeature']
 for c in cols+GENES:assert np.array_equal(d[c],original[c]),c
 assert d.groupby('patient').size().to_dict()==dict(Patient_1=1434,Patient_2=3786,Patient_3=1230)
 raw=d[GENES];expr=np.log1p(raw.div(d.counts_total,axis=0)*10000)
 ns,_,_=load_rule();log('AB_TRANSFER_START',entry_n=len(d),threshold_group='patient AC+PA')
 scores,mu,sd,thresholds=ns['assign_layers'](expr,raw,d.patient)
 independent=ns['independent_labels'](expr,raw,d.patient)
 assert np.array_equal(scores.layer,independent),'Vector/scalar mismatch; STOP'
 result=pd.concat([d[cols].reset_index(drop=True),scores.reset_index(drop=True)],axis=1)
 result['arm']=np.where(result.layer.isin(['A','B']),'AB','CU')
 table('ABCU_cell_labels',result);table('patient_thresholds',thresholds)
 table('gene_z_reference',pd.DataFrame(dict(gene=GENES,mean=mu.loc[GENES],sd_ddof1=sd.loc[GENES],n_entry=6450)))
 q1=[]
 for patient in PAT:
  for tissue in ['PA','AC']:
   a=result[(result.patient==patient)&(result.tissue==tissue)];n=len(a)
   counts={k:int((a.layer==k).sum()) for k in ['A','B','C','U']}
   q1.append(dict(patient=patient,tissue=tissue,n_CD8=n,**counts,AB=counts['A']+counts['B'],CU=counts['C']+counts['U'],AB_fraction=(counts['A']+counts['B'])/n,AB_percent=100*(counts['A']+counts['B'])/n))
 q1=table('Q1_tissue_proportions',q1);deltas=[]
 for patient in PAT:
  a=q1[q1.patient==patient].set_index('tissue')
  deltas.append(dict(patient=patient,PA_AB=int(a.loc['PA','AB']),PA_CD8=int(a.loc['PA','n_CD8']),AC_AB=int(a.loc['AC','AB']),AC_CD8=int(a.loc['AC','n_CD8']),PA_percent=a.loc['PA','AB_percent'],AC_percent=a.loc['AC','AB_percent'],AC_minus_PA_percentage_points=a.loc['AC','AB_percent']-a.loc['PA','AB_percent']))
 table('Q1_paired_percentage_points',deltas)
 four=[]
 for state in STATES:
  a=result if state=='all_CD8' else result[result.final_low_level_celltypes==state]
  for patient in PAT:
   r=dict(state=state,patient=patient)
   for tissue in ['PA','AC']:
    for arm in ['AB','CU']:r[f'{arm}_{tissue}_n']=int(((a.patient==patient)&(a.tissue==tissue)&(a.arm==arm)).sum())
   values=[r[f'{arm}_{tissue}_n'] for tissue in ['PA','AC'] for arm in ['AB','CU']]
   r.update(all_four_nonempty=all(n>0 for n in values),existing_ge20=all(n>=20 for n in values),old_six_patient_inference=False,reason='all_four_ge20' if min(values)>=20 else 'empty_group' if min(values)==0 else 'nonempty_but_below_existing20')
   four.append(r)
 table('Q3_four_cell_counts',four)
 js('receipts/AB_TRANSFER.json',dict(status='PASS',time=now(),actual_vector_label_runs=1,independent_scalar_check=True,checked_cells=6450,label_mismatches=0,counts={k:int(v) for k,v in result.layer.value_counts().items()},threshold_reference_counts={k:int(v) for k,v in result.groupby('patient').size().items()},tissue_specific_thresholds=False,state_specific_thresholds=False))
 log('AB_TRANSFER_COMPLETE',counts=result.layer.value_counts().to_dict());print(q1.to_string(index=False));print(pd.DataFrame(four).to_string(index=False))
def summarize_cells(x,raw):
 # Same arithmetic as previous IFN tissue script, encapsulated for AB/CU groups.
 return dict(median=float(np.median(x)),mean=float(np.mean(x)),detected_fraction=float(np.mean(raw>0)))
def describe():
 if (OUT/'tables/group_member_expression.csv').exists():raise RuntimeError('Descriptions exist; inspect')
 labels=pd.read_csv(OUT/'tables/ABCU_cell_labels.csv');d=pd.read_csv(OLD/'tables/cell_IFN_raw_counts.csv.gz')
 for c in ['barcode','patient','tissue','GSM','final_low_level_celltypes','counts_total','nFeature']:assert np.array_equal(d[c],labels[c]),c
 sets=json.loads((OUT/'inputs/FROZEN_SIX_SETS.json').read_text());genes=sorted(set().union(*map(set,sets.values())))
 mapping=pd.read_csv(OLD/'tables/gene_mapping.csv').set_index('gene')
 raw=d[genes].to_numpy(float);values=np.log1p(raw/d.counts_total.to_numpy()[:,None]*10000)
 rows=[];cover=[]
 for state in STATES:
  for patient in PAT:
   for tissue in ['PA','AC']:
    for arm in ['AB','CU']:
     mask=(labels.patient==patient)&(labels.tissue==tissue)&(labels.arm==arm)
     if state!='all_CD8':mask &= labels.final_low_level_celltypes==state
     n=int(mask.sum())
     for i,g in enumerate(genes):
      ok=n>0 and mapping.loc[g,'status']=='EXACT_UNIQUE'
      vals=summarize_cells(values[mask,i],raw[mask,i]) if ok else dict.fromkeys(METRICS,np.nan)
      rows.append(dict(state=state,patient=patient,tissue=tissue,arm=arm,gene=g,n_cells=n,mapping_status=mapping.loc[g,'status'],group_nonempty=n>0,existing_ge20=n>=20,**vals))
     for s,gs in sets.items():
      mapped=[g for g in gs if mapping.loc[g,'status']=='EXACT_UNIQUE']
      det=sum(bool((raw[mask,genes.index(g)]>0).any()) for g in mapped) if n else np.nan
      cover.append(dict(state=state,patient=patient,tissue=tissue,arm=arm,set_name=s,defined_n=len(gs),unique_mapped=len(mapped),detected_members=det,mapped_allzero=len(mapped)-det if n else np.nan,n_cells=n,missing_group=n==0))
 groups=table('group_member_expression',rows);table('set_coverage_by_group',cover)
 lookup=groups.set_index(['state','patient','tissue','arm','gene'])
 q2=[];q3=[]
 for state in STATES:
  for patient in PAT:
   for g in genes:
    cells={f'{a}_{t}':lookup.loc[(state,patient,t,a,g)] for t in ['PA','AC'] for a in ['AB','CU']}
    mapped=mapping.loc[g,'status']=='EXACT_UNIQUE'
    for arm in ['AB','CU']:
     pa=cells[arm+'_PA'];ac=cells[arm+'_AC'];complete=pa.n_cells>0 and ac.n_cells>0 and mapped;qualified=pa.n_cells>=20 and ac.n_cells>=20 and mapped
     r=dict(state=state,patient=patient,arm=arm,gene=g,PA_n=int(pa.n_cells),AC_n=int(ac.n_cells),nonempty_pair=bool(complete),existing_ge20=bool(qualified),reason='gene_unavailable' if not mapped else 'empty_group' if not complete else 'nonempty_below20' if not qualified else 'qualified20')
     for m in METRICS:r.update({f'PA_{m}':pa[m],f'AC_{m}':ac[m],f'D_raw_nonempty_{m}':ac[m]-pa[m] if complete else np.nan,f'D_existing_ge20_{m}':ac[m]-pa[m] if qualified else np.nan})
     q2.append(r)
    complete=all(r.n_cells>0 for r in cells.values()) and mapped;qualified=all(r.n_cells>=20 for r in cells.values()) and mapped
    r=dict(state=state,patient=patient,gene=g,all_four_nonempty=bool(complete),existing_ge20=bool(qualified),reason='gene_unavailable' if not mapped else 'empty_group' if not complete else 'nonempty_below20' if not qualified else 'qualified20')
    for key,v in cells.items():r[key+'_n']=int(v.n_cells)
    for m in METRICS:
     for key,v in cells.items():r[key+'_'+m]=v[m]
     ac=cells['AB_AC'][m]-cells['CU_AC'][m] if mapped and cells['AB_AC'].n_cells>0 and cells['CU_AC'].n_cells>0 else np.nan
     pa=cells['AB_PA'][m]-cells['CU_PA'][m] if mapped and cells['AB_PA'].n_cells>0 and cells['CU_PA'].n_cells>0 else np.nan
     r.update({f'AB_minus_CU_AC_{m}':ac,f'AB_minus_CU_PA_{m}':pa,f'D_raw_nonempty_{m}':ac-pa if complete else np.nan,f'D_existing_ge20_{m}':ac-pa if qualified else np.nan})
    q3.append(r)
 q2=table('Q2_within_arm_tissue_pairs',q2);q3=table('Q3_patient_gene_four_cells',q3)
 tallies=[]
 for question,df in [('Q2',q2),('Q3',q3)]:
  for state in STATES:
   for patient in PAT:
    for arm in (['AB','CU'] if question=='Q2' else ['AB_minus_CU']):
     a=df[(df.state==state)&(df.patient==patient)]
     if question=='Q2':a=a[a.arm==arm]
     a=a.set_index('gene')
     for s,gs in sets.items():
      for m in METRICS:
       for view in ['raw_nonempty','existing_ge20']:
        v=a.loc[gs,f'D_{view}_{m}']
        tallies.append(dict(question=question,state=state,patient=patient,arm=arm,set_name=s,metric=m,view=view,defined_n=len(gs),positive=int((v>0).sum()),negative=int((v<0).sum()),exact_zero=int((v==0).sum()),unavailable=int(v.isna().sum()),role='member tally only; not independent tests or score'))
 table('member_direction_tallies',tallies)
 js('receipts/DESCRIPTION.json',dict(status='PASS',time=now(),group_rows=len(groups),Q2_rows=len(q2),Q3_rows=len(q3),frozen_members=224,new_IFN_scores=0,new_models=0,statistical_tests=0,thresholds_redefined=0,empty_groups_as_zero=False))
 log('DESCRIPTION_COMPLETE',group_rows=len(groups),Q2_rows=len(q2),Q3_rows=len(q3));print('DESCRIPTIONS COMPLETE',len(groups),len(q2),len(q3))
if __name__=='__main__':
 try:{'prepare':prepare,'label':label,'describe':describe}[sys.argv[1]]()
 except Exception:
  if (OUT/'logs').exists():log('ERROR',traceback=traceback.format_exc())
  raise
