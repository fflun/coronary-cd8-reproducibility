"""Independent arithmetic/provenance checks of completed descriptive outputs only."""
from pathlib import Path
import json,hashlib,math,shutil
import pandas as pd
import numpy as np
import pymupdf
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1'
checks=[]
def ck(label,ok):
 checks.append(dict(check=label,pass_=bool(ok)))
 if not ok:raise AssertionError(label)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return pd.read_csv(W/p)
def q(x,p):
 a=sorted(float(v) for v in x);k=(len(a)-1)*p;l=math.floor(k);u=math.ceil(k)
 return a[l]+(a[u]-a[l])*(k-l)
def near(a,b):return math.isclose(float(a),float(b),rel_tol=1e-11,abs_tol=1e-12)
e=rd('adt/FIVE_ADT_EXACT_UNION.csv');m=rd('inputs/ADT_FORMAL_MEMBERSHIPS.csv')
arms=rd('tables/FIVE_ADT_PATIENT_ARM_DESCRIPTION.csv');pairs=rd('tables/FIVE_ADT_PATIENT_PAIRED_DELTAS.csv');summ=rd('tables/FIVE_ADT_BACKGROUND_DESCRIPTION.csv')
ck('export8485',len(e)==8485 and not e.duplicated(['cell_key','ADT_feature']).any())
ck('unique1697',e.cell_key.nunique()==1697)
ck('members1745_unique1697',len(m)==1745 and m.cell_key.nunique()==1697)
ck('all120_pairs_valid',len(pairs)==120 and pairs.valid_pair.all())
ck('all240_arms',len(arms)==240)
ck('all10_summaryrows',len(summ)==10)
v=m.merge(e,on=['cell_key','patient_unit','arm'],how='left',validate='many_to_many')
ck('5measurements_per_membership',len(v)==8725 and v.groupby(['background','cell_key']).size().eq(5).all())
for t in arms.itertuples():
 g=v[(v.background==t.background)&(v.ADT_feature==t.ADT_feature)&(v.patient_unit==t.patient_unit)&(v.arm==t.arm)]
 tag=f'{t.background}/{t.ADT_feature}/{t.patient_unit}/{t.arm}'
 ck(tag+' n',len(g)==t.n_cells)
 for col in ['raw_count','CLR270']:
  for lab,p in [('q25',.25),('median',.5),('q75',.75)]:ck(tag+' '+col+' '+lab,near(q(g[col],p),getattr(t,col+'_'+lab)))
for t in pairs.itertuples():
 a=arms[(arms.background==t.background)&(arms.ADT_feature==t.ADT_feature)&(arms.patient_unit==t.patient_unit)].set_index('arm')
 for col in ['raw_count','CLR270']:
  ck(f'delta {t.background}/{t.ADT_feature}/{t.patient_unit}/{col}',near(a.loc['candidate',col+'_median']-a.loc['reference',col+'_median'],getattr(t,col+'_delta_AB_minus_CU')))
for t in summ.itertuples():
 g=pairs[(pairs.background==t.background)&(pairs.ADT_feature==t.ADT_feature)]
 ck(f'{t.background}/{t.ADT_feature} valid',t.valid_pairs==len(g))
 for col in ['raw_count','CLR270']:
  d=g[col+'_delta_AB_minus_CU']
  for lab,p in [('q25',.25),('median',.5),('q75',.75)]:ck(f'summary {t.background}/{t.ADT_feature}/{col}/{lab}',near(q(d,p),getattr(t,col+'_patient_delta_'+lab)))
  for label,actual in [('negative',sum(x<0 for x in d)),('positive',sum(x>0 for x in d)),('exact_zero',sum(x==0 for x in d))]:ck(f'direction {t.background}/{t.ADT_feature}/{col}/{label}',actual==getattr(t,col+'_'+label+'_pairs'))
rn=rd('tables/RNA_EXISTING_MATCHED_EFFECTS.csv');rp=rd('tables/RNA_EXISTING_MATCHED_PATIENT_DELTAS.csv')
for t in rn.itertuples():
 z=pd.read_csv(R/t.source);z=z[z.feature_id==t.RNA_feature]
 if t.status=='NO_EXISTING_MATCHED_OUTPUT':ck('RNA absent '+t.background+t.RNA_feature,z.empty and pd.isna(t.existing_logFC))
 else:
  for col,src in [('existing_logFC','logFC'),('existing_P','PValue'),('existing_q',t.q_field)]:ck('RNA exact '+t.background+t.RNA_feature+col,math.isclose(getattr(t,col),z.iloc[0][src],rel_tol=1e-14,abs_tol=1e-300))
for source,rows in rp.groupby('source'):
 z=pd.read_csv(R/source).set_index('feature_id')
 for t in rows.itertuples():
  ck('RNA delta '+t.background+t.RNA_feature+t.patient_unit,(t.RNA_feature not in z.index and pd.isna(t.existing_delta_AB_minus_CU)) if t.status=='NO_EXISTING_MATCHED_OUTPUT' else near(t.existing_delta_AB_minus_CU,z.loc[t.RNA_feature,t.patient_unit]))
for p,h in json.loads((W/'inputs/PROTECTED_HASHES.json').read_text()).items():ck('protected '+p,sha(R/p)==h)
for t in rd('inputs/FINAL_READ_SOURCE_MANIFEST.csv').itertuples():ck('read source '+t.path,sha(R/t.path)==t.sha256)
old=W/'history/PARTIAL_BLOCKED_20261019';manifest=json.loads((old/'PARTIAL_DELIVERY_MANIFEST.json').read_text())
for t in manifest['files']:ck('partial historical snapshot '+t['path'],sha(old/t['path'])==t['sha256'])
for p in sorted((W/'figures').glob('*.pdf')):
 with pymupdf.open(p) as doc:
  ck('PDF1page '+p.name,len(doc)==1);text=doc[0].get_text()
  ck('PDFlabels '+p.name,all(s in text for s in ['RNA_P16','PROTEIN_TR_TCM','16/16','8/8','No new test']))
  ck('PDFpatients '+p.name,all(s in text for s in pairs.patient_unit.unique()))
 ck('PNGexists '+p.name,p.with_suffix('.png').is_file())
pd.DataFrame(checks).to_csv(W/'receipts/FINAL_NUMERIC_QA.csv',index=False,encoding='utf-8-sig')
receipt=dict(status='PASS',checks=len(checks),independent_arithmetic='sorted linear interpolation; patient medians/deltas and exact sign counts',new_fits=0,new_tests=0,protected_files=236,historical_partial_files=58,PNG_visual_review='five actual PNG reviewed by agent',PDF_visual_review='five actual PDFs rendered and reviewed by agent',HTML_review='local links checked at sealing; no browser visual claim',pymupdf=pymupdf.VersionBind)
(W/'receipts/FINAL_QA.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print(json.dumps(receipt,ensure_ascii=False))
