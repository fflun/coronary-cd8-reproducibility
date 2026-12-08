from pathlib import Path
import json,shutil,datetime
import numpy as np,pandas as pd
from g314596_control import RUN,ROOT,sha,put
OUT=RUN/'analysis01';OUT.mkdir(exist_ok=False)
for s in ['inputs','code','logs','tables','figures']: (OUT/s).mkdir()
rec=RUN/'recovery01';cells=pd.read_csv(rec/'rule_transfer/cell_rule_sidecar.csv')
bg=cells[cells.frozen_naive_Tcm_like_annotation].copy();assert len(bg)==1435 and bg.sampleID.nunique()==26
def indices(pt,ref):
 d=bg[bg.patient_unit==pt];return d[d.layer.isin(['A','B'])],d[d.layer.isin(ref)]
pts=sorted(bg.patient_unit.unique());ledger=[];main=[];up=[]
for pt in pts:
 a,c=indices(pt,['C','U']);u=c[c.layer=='U'];p=len(a)>=5 and len(c)>=10;q=len(a)>=5 and len(u)>=10
 if p:main.append(pt)
 if q:up.append(pt)
 ledger.append(dict(patient_unit=pt,sampleID=a.sampleID.iloc[0] if len(a) else c.sampleID.iloc[0],candidate=len(a),CU=len(c),U=len(u),primary_eligible=p,U_eligible=q))
assert len(main)==16 and sum(x['candidate'] for x in ledger if x['primary_eligible'])==903 and sum(x['CU'] for x in ledger if x['primary_eligible'])==399
branches=[];members=[];status=[]
def add(name,patients,ref,depth=False):
 rows=[];ds=[]
 for pt in patients:
  a,b=indices(pt,ref)
  if depth:
   mask=np.ones(len(a),dtype=bool)
   for field in ['full_gene_UMI','full_nFeature']:
    av=np.log1p(a[field]);bv=np.log1p(b[field]);mask &= av.between(bv.min(),bv.max(),inclusive='both').to_numpy()
   a=a[mask]
  ds.append(dict(patient_unit=pt,candidate=len(a),reference=len(b)))
  for arm,sub in [('reference',b),('candidate',a)]:
   for key in sub.cell_key:rows.append(dict(branch=name,patient_unit=pt,sampleID=sub.sampleID.iloc[0],arm=arm,library=name+'__'+sub.sampleID.iloc[0]+'__'+arm,cell_key=key))
 okay=len(patients)>=6 and all(x['candidate']>=5 and x['reference']>=10 for x in ds)
 status.append(dict(branch=name,patients=len(patients),candidate=sum(x['candidate'] for x in ds),reference=sum(x['reference'] for x in ds),run=okay,reason='READY' if okay else 'ORIGINAL_COVERAGE_NOT_MET_NO_PATIENT_RESELECTION'))
 if okay:branches.append(name);members.extend(rows)
add('P16',main,['C','U'])
add('U'+str(len(up)),up,['U'])
add('P16_depth',main,['C','U'],True)
add('U'+str(len(up))+'_depth',up,['U'],True)
if up!=main:add('P_sameU',up,['C','U'])
for pt in main:
 sample=bg[bg.patient_unit==pt].sampleID.iloc[0];add('LOO_'+sample,[x for x in main if x!=pt],['C','U'])
pd.DataFrame(members).to_csv(OUT/'inputs/branch_members.csv',index=False)
pd.DataFrame(status).to_csv(OUT/'inputs/branch_status.csv',index=False)
pd.DataFrame(ledger).to_csv(OUT/'inputs/patient_eligibility.csv',index=False)
features=pd.read_csv(rec/'full_input_export_v2/RNA_features.csv').feature.tolist();ep=pd.read_csv(RUN/'inputs/endpoints.csv')
ep['previous_GSE246315_target_feature_ids']=ep.target_feature_ids
ep['target_feature_ids']=ep.source_symbol.where(ep.source_symbol.isin(features))
ep['mapping_status']=np.where(ep.source_symbol.isin(features),'EXACT_UNIQUE_SYMBOL_IN_SOURCE_RNA','SYMBOL_ABSENT')
ep['feature_present']=ep.source_symbol.isin(features);ep.to_csv(OUT/'inputs/endpoints.csv',index=False)
defs=pd.read_csv(RUN/'inputs/definition.csv');assert not set(ep.source_symbol)&set(defs.gene)
defs['previous_discovery_feature_ids']=defs.feature_ids;defs['feature_ids']=defs.gene.where(defs.gene.isin(features));defs.to_csv(OUT/'inputs/definition.csv',index=False)
disc=pd.read_csv(RUN/'inputs/discovery.csv');core=disc[disc.FDR<.05][['pathway','NES','FDR']];assert len(core)==17
core.rename(columns={'NES':'discovery_NES','FDR':'discovery_FDR'}).to_csv(OUT/'inputs/core17.csv',index=False)
protected=[]
for src,n in [(RUN/'inputs/gene_sets41.json','gene_sets41.json'),(RUN/'inputs/discovery.csv','discovery.csv'),(RUN/'inputs/GSE246315_all41.csv','GSE246315_all41.csv'),(rec/'rule_transfer/cell_rule_sidecar.csv','cells.csv'),(rec/'full_input_export_v2/input_export_receipt.json','counts_source_receipt.json')]:
 shutil.copy2(src,OUT/'inputs'/n);protected.append(dict(path=str(src),sha256=sha(src)))
for n in ['HUMAN_GSE246315_paired_replication_v1b.R','HUMAN_GSE246315_FROZEN41_run.R']:
 src=RUN/'code'/n;shutil.copy2(src,OUT/'code'/n);protected.append(dict(path=str(src),sha256=sha(src)))
cfg=dict(task='HUMAN-GSE314596-FROZEN-AB-PROGRAM-01',authorized_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),background='Existing frozen cd8_partition_reviewed_v1=6 naive_Tcm_like; explicitly approved cohort annotation adaptation',background_cells=1435,main='P16',branches=branches,seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,workers=2,internal_threads=1,core17_sha256=sha(OUT/'inputs/core17.csv'),gene_sets_SHA256=sha(OUT/'inputs/gene_sets41.json'),counts_SHA256='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f',ABCU_recomputed=False,protected_inputs=protected,staged=[dict(path=p.relative_to(OUT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for folder in ['inputs','code'] for p in sorted((OUT/folder).iterdir())])
put(OUT/'design_freeze.json',cfg)
print(pd.DataFrame(status).to_string(index=False));print('FROZEN',len(branches),'branches')
