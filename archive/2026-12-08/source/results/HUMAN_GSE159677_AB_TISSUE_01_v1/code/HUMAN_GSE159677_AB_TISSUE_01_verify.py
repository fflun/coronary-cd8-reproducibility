"""Independent descriptive arithmetic from small cached inputs; no model or label rerun."""
import sys,json,math,statistics,hashlib
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import pandas as pd
import numpy as np
OUT=ROOT/'results/HUMAN_GSE159677_AB_TISSUE_01_v1';OLD=ROOT/'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1'
checks=[]
def check(name,passed):
 checks.append(dict(check=name,passed=bool(passed)))
 if not passed:raise AssertionError(name)
def close(a,b):return (pd.isna(a) and pd.isna(b)) or math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-12)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
labels=pd.read_csv(OUT/'tables/ABCU_cell_labels.csv');raw=pd.read_csv(OLD/'tables/cell_IFN_raw_counts.csv.gz')
sets=json.loads((OUT/'inputs/FROZEN_SIX_SETS.json').read_text());genes=sorted(set().union(*map(set,sets.values())))
check('6450 unique labels',len(labels)==6450 and labels.barcode.is_unique)
check('frozen membership file',sha(OUT/'inputs/FROZEN_SIX_SETS.json')==sha(OLD/'inputs/FROZEN_SIX_SETS.json'))
for c in ['barcode','patient','tissue','GSM','final_low_level_celltypes','counts_total','nFeature']:check('input key '+c,np.array_equal(labels[c],raw[c]))
check('AB/CU exact partition',np.array_equal(labels.arm,np.where(labels.layer.isin(['A','B']),'AB','CU')))
qs=pd.read_csv(OUT/'tables/patient_thresholds.csv')
check('threshold groups3',set(qs.patient_unit)==set(labels.patient) and len(qs)==36)
for p,a in qs.groupby('patient_unit'):check('joint tissue threshold count '+p,set(a.n_entry)=={int((labels.patient==p).sum())})
q1=pd.read_csv(OUT/'tables/Q1_tissue_proportions.csv')
for r in q1.itertuples():
 a=labels[(labels.patient==r.patient)&(labels.tissue==r.tissue)]
 check(f'Q1 count {r.patient}/{r.tissue}',len(a)==r.n_CD8 and all(int((a.layer==k).sum())==getattr(r,k) for k in ['A','B','C','U']) and r.A+r.B==r.AB and r.C+r.U==r.CU)
 check(f'Q1 proportions {r.patient}/{r.tissue}',close(r.AB_fraction,r.AB/r.n_CD8) and close(r.AB_percent,100*r.AB/r.n_CD8))
qd=pd.read_csv(OUT/'tables/Q1_paired_percentage_points.csv')
for r in qd.itertuples():check('Q1 paired '+r.patient,close(r.AC_minus_PA_percentage_points,100*r.AC_AB/r.AC_CD8-100*r.PA_AB/r.PA_CD8))
four=pd.read_csv(OUT/'tables/Q3_four_cell_counts.csv')
for r in four.itertuples():
 a=labels[labels.patient==r.patient]
 if r.state!='all_CD8':a=a[a.final_low_level_celltypes==r.state]
 ns=[]
 for tissue in ['PA','AC']:
  for arm in ['AB','CU']:
   n=int(((a.tissue==tissue)&(a.arm==arm)).sum());ns.append(n);check(f'four count {r.state}/{r.patient}/{tissue}/{arm}',n==getattr(r,f'{arm}_{tissue}_n'))
 check(f'four eligibility {r.state}/{r.patient}',r.all_four_nonempty==all(n>0 for n in ns) and r.existing_ge20==all(n>=20 for n in ns) and not r.old_six_patient_inference)
g=pd.read_csv(OUT/'tables/group_member_expression.csv').set_index(['state','patient','tissue','arm','gene'])
check('8064 full group positions',len(g)==8064 and g.index.is_unique)
maxerr=0.
for (state,patient,tissue,arm),a in g.groupby(level=[0,1,2,3],sort=False):
 mask=(labels.patient==patient)&(labels.tissue==tissue)&(labels.arm==arm)
 if state!='all_CD8':mask &= labels.final_low_level_celltypes==state
 d=raw.loc[mask];totals=d.counts_total.tolist()
 for gene in genes:
  r=g.loc[(state,patient,tissue,arm,gene)]
  check(f'group n {state}/{patient}/{tissue}/{arm}/{gene}',r.n_cells==len(d) and r.group_nonempty==(len(d)>0) and r.existing_ge20==(len(d)>=20))
  if not len(d) or r.mapping_status!='EXACT_UNIQUE':
   check(f'NA {state}/{patient}/{tissue}/{arm}/{gene}',all(pd.isna(r[m]) for m in ['median','mean','detected_fraction']));continue
  values=[math.log1p(x/t*10000) for x,t in zip(d[gene],totals)]
  expected=dict(median=statistics.median(values),mean=statistics.fmean(values),detected_fraction=sum(x>0 for x in d[gene])/len(d))
  check(f'group arithmetic {state}/{patient}/{tissue}/{arm}/{gene}',all(close(r[m],expected[m]) for m in expected))
  maxerr=max(maxerr,abs(r['mean']-expected['mean']),abs(r['median']-expected['median']))
q2=pd.read_csv(OUT/'tables/Q2_within_arm_tissue_pairs.csv');q3=pd.read_csv(OUT/'tables/Q3_patient_gene_four_cells.csv')
check('Q2 positions',len(q2)==4032 and not q2.duplicated(['state','patient','arm','gene']).any())
check('Q3 positions',len(q3)==2016 and not q3.duplicated(['state','patient','gene']).any())
for r in q2.itertuples():
 pa=g.loc[(r.state,r.patient,'PA',r.arm,r.gene)];ac=g.loc[(r.state,r.patient,'AC',r.arm,r.gene)]
 valid=r.PA_n>0 and r.AC_n>0 and pa.mapping_status=='EXACT_UNIQUE';qual=r.PA_n>=20 and r.AC_n>=20 and pa.mapping_status=='EXACT_UNIQUE'
 for m in ['median','mean','detected_fraction']:
  expected=ac[m]-pa[m] if valid else np.nan
  check(f'Q2 {m}/{r.state}/{r.patient}/{r.arm}/{r.gene}',close(getattr(r,'PA_'+m),pa[m]) and close(getattr(r,'AC_'+m),ac[m]) and close(getattr(r,'D_raw_nonempty_'+m),expected) and close(getattr(r,'D_existing_ge20_'+m),expected if qual else np.nan))
for r in q3.itertuples():
 vals={f'{a}_{t}':g.loc[(r.state,r.patient,t,a,r.gene)] for a in ['AB','CU'] for t in ['AC','PA']}
 valid=all(v.n_cells>0 for v in vals.values()) and vals['AB_AC'].mapping_status=='EXACT_UNIQUE';qual=all(v.n_cells>=20 for v in vals.values()) and vals['AB_AC'].mapping_status=='EXACT_UNIQUE'
 for m in ['median','mean','detected_fraction']:
  expected=math.fsum([vals['AB_AC'][m],-vals['CU_AC'][m],-vals['AB_PA'][m],vals['CU_PA'][m]]) if valid else np.nan
  check(f'Q3 {m}/{r.state}/{r.patient}/{r.gene}',all(close(getattr(r,k+'_'+m),v[m]) for k,v in vals.items()) and close(getattr(r,'D_raw_nonempty_'+m),expected) and close(getattr(r,'D_existing_ge20_'+m),expected if qual else np.nan))
tally=pd.read_csv(OUT/'tables/member_direction_tallies.csv')
for r in tally.itertuples():
 df=q2 if r.question=='Q2' else q3;a=df[(df.state==r.state)&(df.patient==r.patient)&df.gene.isin(sets[r.set_name])]
 if r.question=='Q2':a=a[a.arm==r.arm]
 v=a[f'D_{r.view}_{r.metric}']
 check(f'tally {r.question}/{r.state}/{r.patient}/{r.arm}/{r.set_name}/{r.metric}/{r.view}',(r.positive,r.negative,r.exact_zero,r.unavailable)==(int((v>0).sum()),int((v<0).sum()),int((v==0).sum()),int(v.isna().sum())))
post=[]
for r in json.loads((OUT/'inputs/PROTECTED_PRE.json').read_text(encoding='utf-8')):
 p=ROOT/r['path'];same=p.exists() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'];check('protected '+r['path'],same);post.append(dict(**r,unchanged=same))
(OUT/'receipts/PROTECTED_POST.json').write_text(json.dumps(post,ensure_ascii=False,indent=2),encoding='utf-8')
pd.DataFrame(checks).to_csv(OUT/'tables/verification_checks.csv',index=False,encoding='utf-8-sig')
receipt=dict(status='PASS',time=datetime.now(timezone.utc).isoformat(),check_records=len(checks),failures=0,max_independent_arithmetic_error=maxerr,protected_files=len(post),label_rerun=False,full_object_reads=0,new_models=0)
(OUT/'receipts/VERIFICATION.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt,indent=2))
