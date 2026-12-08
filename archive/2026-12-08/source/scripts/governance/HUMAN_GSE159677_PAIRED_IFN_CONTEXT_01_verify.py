"""Verification from the small raw-count export; no RDS reread or new inference."""
import sys,json,math,statistics,hashlib,shutil
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import numpy as np
import pandas as pd
OUT=ROOT/'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
checks=[]
def check(name,passed,units=1):
 checks.append(dict(check=name,pass_=bool(passed),checked_units=int(units)))
 if not passed:raise AssertionError(name)
def close(a,b):return (pd.isna(a) and pd.isna(b)) or math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-12)
d=pd.read_csv(OUT/'tables/cell_IFN_raw_counts.csv.gz')
old=pd.read_csv(ROOT/'results/HUMAN_GSE159677_UP32_READINESS_01_v1/fixed_CD8_program_counts.csv').set_index('barcode').loc[d.barcode].reset_index()
for c in ['barcode','patient','tissue','GSM','final_low_level_celltypes','counts_total','nFeature']:
 check('old metadata/depth closure '+c,np.array_equal(d[c],old[c]),len(d))
sets=json.loads((OUT/'inputs/FROZEN_SIX_SETS.json').read_text(encoding='utf-8'))
genes=sorted(set().union(*map(set,sets.values())))
mapping=pd.read_csv(OUT/'tables/gene_mapping.csv').set_index('gene')
overlap=sorted(g for g in set(genes)&set(old.columns) if mapping.loc[g,'status']=='EXACT_UNIQUE')
for g in overlap:
 check('old cached count overlap '+g,np.array_equal(d[g],old[g],equal_nan=True),len(d))
check('frozen sets exact bytes',sha(OUT/'inputs/FROZEN_SIX_SETS.json')==sha(ROOT/'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/inputs/FROZEN_SIX_SETS.json'))
t=pd.read_csv(OUT/'tables/tissue_member_expression.csv').set_index(['state','patient','tissue','gene'])
pairs=pd.read_csv(OUT/'tables/paired_patient_members.csv')
check('complete tissue positions',len(t)==224*3*3*2 and t.index.is_unique,len(t))
check('complete paired positions',len(pairs)==224*3*3 and not pairs.duplicated(['state','patient','gene']).any(),len(pairs))
max_mean=0.;max_median=0.
for state in ['all_CD8','CD8_TEM','CD8_TEFF']:
 for patient in ['Patient_1','Patient_2','Patient_3']:
  for tissue in ['PA','AC']:
   a=d[(d.patient==patient)&(d.tissue==tissue)]
   if state!='all_CD8':a=a[a.final_low_level_celltypes==state]
   totals=a.counts_total.tolist()
   for g in genes:
    saved=t.loc[(state,patient,tissue,g)]
    if mapping.loc[g,'status']!='EXACT_UNIQUE':
     check(f'missing preserved {state}/{patient}/{tissue}/{g}',all(pd.isna(saved[c]) for c in ['median','mean','count_sum','detected_cells','detected_fraction']))
     continue
    raw=a[g].tolist();v=[math.log1p(x/z*10000) for x,z in zip(raw,totals)]
    med=statistics.median(v) if v else np.nan;mean=statistics.fmean(v) if v else np.nan
    check(f'tissue arithmetic {state}/{patient}/{tissue}/{g}',close(saved['median'],med) and close(saved['mean'],mean) and close(saved.count_sum,math.fsum(raw)) and close(saved.detected_cells,sum(x>0 for x in raw)) and close(saved.detected_fraction,sum(x>0 for x in raw)/len(raw)),5)
    max_mean=max(max_mean,abs(saved['mean']-mean));max_median=max(max_median,abs(saved['median']-med))
for r in pairs.itertuples():
 pa=t.loc[(r.state,r.patient,'PA',r.gene)];ac=t.loc[(r.state,r.patient,'AC',r.gene)]
 eligible=pa.n_cells>=20 and ac.n_cells>=20 and mapping.loc[r.gene,'status']=='EXACT_UNIQUE'
 check(f'eligibility {r.state}/{r.patient}/{r.gene}',r.eligible==eligible)
 for metric in ['median','mean','detected_fraction']:
  check(f'paired subtraction {metric}/{r.state}/{r.patient}/{r.gene}',close(getattr(r,'PA_'+metric),pa[metric]) and close(getattr(r,'AC_'+metric),ac[metric]) and close(getattr(r,'D_'+metric),ac[metric]-pa[metric] if eligible else np.nan),3)
cons=pd.read_csv(OUT/'tables/member_direction_consistency.csv')
for r in cons.itertuples():
 a=pairs[(pairs.state==r.state)&(pairs.gene==r.gene)&pairs.eligible]['D_'+r.metric]
 check(f'direction counts {r.metric}/{r.state}/{r.gene}',(r.up,r.down,r.zero,r.n_eligible_patients)==(int((a>0).sum()),int((a<0).sum()),int((a==0).sum()),len(a)),4)
 check(f'equal patient mean {r.metric}/{r.state}/{r.gene}',close(r.equal_patient_mean_D,statistics.fmean(a) if len(a)==3 else np.nan))
tall=pd.read_csv(OUT/'tables/set_member_direction_tallies.csv')
for r in tall.itertuples():
 a=pairs[(pairs.state==r.state)&(pairs.patient==r.patient)&pairs.gene.isin(sets[r.set_name])]['D_'+r.metric]
 check(f'set tally {r.metric}/{r.state}/{r.patient}/{r.set_name}',(r.positive,r.negative,r.exact_zero,r.unavailable,r.defined_n)==(int((a>0).sum()),int((a<0).sum()),int((a==0).sum()),int(a.isna().sum()),len(sets[r.set_name])),5)
cov=pd.read_csv(OUT/'tables/set_coverage_overall.csv')
for r in cov.itertuples():
 gs=sets[r.set_name];valid=[g for g in gs if mapping.loc[g,'status']=='EXACT_UNIQUE']
 detected=sum((d[g]>0).any() for g in valid)
 check('coverage '+r.set_name,(r.unique_mapped,r.detected_CD8,r.mapped_allzero)==(len(valid),detected,len(valid)-detected),3)
check('no inferential fields',not any(c in pairs.columns for c in ['P','q','pvalue','FDR','NES','score']))
post=[]
for r in json.loads((OUT/'inputs/PROTECTED_PRE.json').read_text(encoding='utf-8')):
 path=ROOT/r['path'];same=path.exists() and path.stat().st_size==r['bytes'] and sha(path)==r['sha256']
 check('protected unchanged '+r['path'],same)
 post.append(dict(**r,unchanged=same))
(OUT/'receipts/PROTECTED_POST.json').write_text(json.dumps(post,ensure_ascii=False,indent=2),encoding='utf-8')
pd.DataFrame(checks).to_csv(OUT/'tables/verification_checks.csv',index=False,encoding='utf-8-sig')
receipt=dict(status='PASS',time=datetime.now(timezone.utc).isoformat(),check_records=len(checks),checked_scalar_units=sum(x['checked_units'] for x in checks),failed=0,source_count_overlap_genes=len(overlap),max_absolute_mean_difference=max_mean,max_absolute_median_difference=max_median,protected_files_unchanged=len(post),independent_arithmetic='Python statistics/math from raw small export; not a second biological pipeline',RDS_reread=False,visual_review='separate required')
(OUT/'receipts/VERIFICATION.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
shutil.copy2(Path(__file__),OUT/'code'/Path(__file__).name)
print(json.dumps(receipt,indent=2))
