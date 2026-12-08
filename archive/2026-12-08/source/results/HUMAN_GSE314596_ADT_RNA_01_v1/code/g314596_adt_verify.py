import json,hashlib
from pathlib import Path
import pandas as pd,numpy as np
from g314596_adt_control import W,sha,put
cfg=json.loads((W/'config.json').read_text());checks=[]
def check(name,condition,detail):
 checks.append(dict(check=name,PASS=bool(condition),detail=str(detail)))
 assert condition,(name,detail)
f=pd.read_csv(W/'inputs/frozen_cells.csv').set_index('cell_key');c=pd.read_csv(W/'tables/full_cd8/cell_values_scores.csv.gz').set_index('cell_key');c=c.loc[f.index]
check('frozen_cell_keys_unique_exact',f.index.is_unique and c.index.is_unique and len(c)==13330,len(c))
for col in ['sampleID','patient_unit','layer','cd8_partition_reviewed_v1','frozen_naive_Tcm_like_annotation']:
 check('frozen_'+col,np.array_equal(f[col].values,c[col].values),'exact')
for col in ['memory','terminal','S','effector','cytotoxic']:
 err=np.max(np.abs(f[col]-c['frozen_'+col]));check('unchanged_score_'+col,err<1e-12,err)
check('ABCU_counts',c.layer.value_counts().to_dict()==dict(A=1295,B=1624,C=5114,U=5297),c.layer.value_counts().to_dict())
d=pd.read_csv(W/'remote/prepare01/all_ADT_depth_denominator.csv.gz').set_index('source_cell_key');keys=c.index.str.replace('^atlas_GSE314596_','',regex=True);v=d.loc[keys]
check('ADT_sample_match',np.array_equal(c.sampleID.values,v.sampleID.values),'all13330')
check('ADT_nonzero',np.all(v.ADT_UMI>0),int((v.ADT_UMI==0).sum()))
for m in cfg['core_ADT']:
 z=np.log1p(c['ADT_raw_'+m].values/v.CLR_denominator.values);err=np.max(np.abs(z-c['ADT_CLR_'+m].values));check('CLR_arithmetic_'+m,err<1e-12,err)
raw=pd.read_csv(W/'remote/prepare01/frozen_RNA_program_raw_counts.csv.gz',index_col=0).loc[:,c.index]
ln=np.log1p(raw.divide(c.full_gene_UMI,axis=1)*10000)
programs=dict(cfg['old_programs']);programs.update({'D_'+k:v for k,v in cfg['discovery_programs'].items()})
maxerr=0;nc=0
measured_set=set(raw.index[~raw.isna().all(axis=1)])
for pt,idx in c.groupby('patient').groups.items():
 ranks=(ln.loc[:,idx].rank(axis=1,method='average')-.5)/len(idx)
 variable_set=set(ln.index[ln.loc[:,idx].nunique(axis=1)>1])
 for name,gs in programs.items():
  present=[g for g in gs if g in measured_set];variable=[g for g in present if g in variable_set]
  eligible=len(present)>=max(3,int(np.ceil(.8*len(gs)))) and len(variable)>=3
  obs=c.loc[idx,name]
  if eligible:
   z=ranks.loc[present].mean();err=float(np.max(np.abs(z-obs)));maxerr=max(maxerr,err);nc+=len(idx)
  else:check('score_ineligible_NA_'+pt+'_'+name,obs.isna().all(),len(obs))
check('independent_Python_midrank_all_programs',maxerr<1e-12,dict(n_values=nc,max_abs_error=maxerr))
coverage=[]
for pt,cc in c.groupby('patient'):
 sam=cc.sampleID.unique();assert len(sam)==1
 vv=d[d.sampleID==sam[0]]
 row=dict(patient=pt,sampleID=sam[0],source_ADT_cells=len(vv),source_ADT_nonzero=int((vv.ADT_UMI>0).sum()),frozen_CD8=len(cc),cluster6=int(cc.frozen_naive_Tcm_like_annotation.sum()),ADT_UMI_min=cc.ADT_UMI.min(),ADT_UMI_median=cc.ADT_UMI.median())
 for lab in 'ABCU':row[lab]=int((cc.layer==lab).sum())
 coverage.append(row)
pd.DataFrame(coverage).to_csv(W/'tables/sample_matching_coverage.csv',index=False)
for scope in ['full_cd8','cluster6']:
 td=W/'tables'/scope;cc=pd.read_csv(td/'cell_values_scores.csv.gz');ll=pd.read_csv(td/'cell_labels_all_schemes.csv.gz');gg=pd.read_csv(td/'patient_gates.csv');expected=13330 if scope=='full_cd8' else 1435
 check(scope+'_counts',len(cc)==expected and cc.patient.nunique()==26 and len(ll)==expected*18,dict(cells=len(cc),labels=len(ll)))
 if scope=='cluster6':check('cluster6_frozen_members',set(cc.cell_key)==set(f.index[f.frozen_naive_Tcm_like_annotation]),len(cc))
 dd=cc.set_index('cell_key');err=0
 for _,g in gg.iterrows():
  vv=dd[dd.patient==g.patient];x=vv.ADT_CLR_PD1;y=vv.ADT_CLR_CD127
  for typ in ['binary4','three_level6']:
   obs=ll[(ll.patient==g.patient)&(ll.scheme==g.scheme)&(ll.grouping==typ)].set_index('cell_key').phenotype.reindex(vv.index)
   if not np.isfinite(g.PD1_lower) or not np.isfinite(g.CD127_gate) or (typ=='three_level6' and not np.isfinite(g.PD1_upper)):pred=np.repeat('UNRESOLVED',len(vv))
   else:
    if typ=='binary4':a=np.where(x<=g.PD1_lower,'PD1low','PD1expr')
    else:a=np.where(x<=g.PD1_lower,'PD1low',np.where(x<=g.PD1_upper,'PD1int','PD1high'))
    pred=np.char.add(a,np.where(y<=g.CD127_gate,'_CD127low','_CD127high'))
   err+=int(np.sum(pred!=obs.values))
 check(scope+'_independent_labels',err==0,err)
 # Independently recompute all group means directly from cells and labels.
 joined=ll.merge(cc,on=['cell_key','patient'],validate='many_to_one');means=pd.read_csv(td/'patient_feature_summaries.csv');features=means.feature.unique().tolist()
 agg=joined.groupby(['patient','scheme','grouping','phenotype'])[features].mean().stack(future_stack=True).rename('computed').reset_index();agg.columns=['patient','scheme','grouping','phenotype','feature','computed'];j=means.merge(agg,how='left',on=['patient','scheme','grouping','phenotype','feature']);diff=(j['mean']-j.computed).abs();err=diff.max()
 check(scope+'_independent_group_means',err<1e-12 and np.array_equal(j['mean'].isna(),j.computed.isna()),err)
fg=pd.read_csv(W/'tables/full_cd8/patient_gates.csv').set_index(['patient','scheme']);sg=pd.read_csv(W/'tables/cluster6/patient_gates.csv').set_index(['patient','scheme']);cols=['PD1_lower','PD1_upper','CD127_gate'];check('gates_shared_between_scopes',fg[cols].equals(sg[cols]),'exact')
for ent in json.loads((W/'input_manifest.json').read_text(encoding='utf8')):
 if Path(ent['source']).name not in ['STATUS.md','PROJECT_CURRENT.md','AGENTS.md']:
  check('protected_source_'+ent['staged'],sha(ent['source'])==ent['sha256'],ent['sha256'])
pd.DataFrame(checks).to_csv(W/'tables/independent_verification.csv',index=False)
put(W/'receipts/independent_verification.json',dict(status='PASS',checks=len(checks),max_program_score_error=maxerr,all_program_values_checked=nc))
print('INDEPENDENT_VERIFY_PASS',len(checks),maxerr,nc)
