"""Independent source/figure-encoding checks, not new biological tests."""
from pathlib import Path
import json, hashlib, csv, re, shutil, datetime
import pandas as pd
import numpy as np
import fitz
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1';S=R/'results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1'
def rd(p):return pd.read_csv(p,keep_default_na=False,dtype=str,encoding='utf-8-sig')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def ck(n,b):
 checks.append({'check':n,'passed':bool(b)})
 if not b:raise AssertionError(n)
def num(x):
 try:return float(x)
 except:return np.nan
def eq(a,b):return (not np.isfinite(num(a)) and not np.isfinite(num(b))) or num(a)==num(b)
def put(n,x):(W/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
manifest=rd(W/'tables/SOURCE_MANIFEST.csv')
for _,z in manifest.iterrows():ck('source SHA '+z.path,sha(R/z.path)==z.sha256)
for z in json.loads((S/'DELIVERY_MANIFEST.json').read_text(encoding='utf-8'))['files']:ck('previous frozen delivery '+z['path'],sha(S/z['path'])==z['sha256'])
for p in (W/'tables').glob('SOURCE_*.csv'):
 if p.name=='SOURCE_MANIFEST.csv':continue
 ck('byte source copy '+p.name,sha(p)==sha(S/'tables'/p.name.removeprefix('SOURCE_')))
E=rd(S/'tables/ALL224_MEMBERS_10_BRANCHES.csv');P=rd(S/'tables/ALL41_AND_SIX_PROGRAMS_EXISTING.csv');L=rd(S/'tables/LE_OBSERVABILITY_ALL_MEMBERS.csv');F=rd(S/'tables/LE_FREQUENCY_ANNOTATED.csv');D=rd(S/'tables/EXISTING_PATIENT_DELTA_LONG.csv')
G=rd(W/'tables/FUNCTION_GENES_ALL_EFFECTS_AND_LE.csv');A=rd(W/'tables/PLOT_VALUE_AUDIT.csv')
ck('110 full focused gene rows',len(G)==110)
for _,z in G.iterrows():
 e=E[(E.branch==z.branch)&(E.gene==z.gene)].iloc[0]
 for c in E.columns:ck('gene source '+z.branch+' '+z.gene+' '+c,z[c]==e[c])
 l=L[(L.branch==z.branch)&(L.gene==z.gene)&(L.family==z.gamma_LE_family)&(L.pathway==z.gamma_LE_pathway)].iloc[0]
 ck('LE state '+z.branch+' '+z.gene,z.gamma_LE_status==l.LE_status)
 f=F[(F.modality==z.modality)&(F.phase==z.phase)&(F.family==z.gamma_LE_family)&(F.pathway==z.gamma_LE_pathway)&(F.gene==z.gene)].iloc[0]
 ck('LE denominator '+z.branch+' '+z.gene,z.within_modality_phase_evaluable_denominator==f.evaluable_branches and z.within_modality_phase_LE_count==f.LE_count)
for _,z in A.iterrows():
 if z.kind=='gene':
  s=G[(G.branch==z.branch)&(G.gene==z['name'])].iloc[0]
  ck('gene plot value '+z.branch+' '+z['name'],eq(z.value,s.logFC) and eq(z.q,s.gene_q))
  ck('gene star '+z.branch+' '+z['name'],('*' in z.annotation)==(num(s.gene_q)<.05))
  ck('gene L '+z.branch+' '+z['name'],('L' in z.annotation)==(s.gamma_LE_status=='IN_LE'))
  ck('gene qNA '+z.branch+' '+z['name'],('qNA' in z.annotation)==(not np.isfinite(num(s.gene_q))))
  ck('gene no color clipping '+z.branch+' '+z['name'],abs(num(s.logFC))<=2)
 else:
  s=P[(P.branch==z.branch)&(P.family=='ORIGINAL41')&(P.pathway==z['name'])].iloc[0]
  ck('pathway plot value '+z.branch+' '+z['name'],eq(z.value,s.NES) and eq(z.q,s.q))
  ck('pathway star '+z.branch+' '+z['name'],('*' in z.annotation)==(num(s.q)<.05))
  ck('pathway NOT_RUN '+z.branch+' '+z['name'],('NOT\nRUN' in z.annotation)==(s.status=='NOT_RUN_EXISTING_SCOPE'))
  if np.isfinite(num(s.NES)):ck('pathway no color clipping '+z.branch+' '+z['name'],abs(num(s.NES))<=2.5)
marks=rd(W/'tables/PATIENT_PLOT_VALUE_AUDIT.csv');ck('470 saved patient points',len(marks)==470)
for _,z in marks.iterrows():
 d=D[(D.branch==z.branch)&(D.gene==z.gene)&(D.patient_unit==z.patient_unit)]
 ck('patient plot exact '+z.branch+' '+z.gene+' '+z.patient_unit,len(d)==1 and z.value==d.iloc[0].existing_delta_log2CPM)
ck('no fabricated depth patient rows',all(marks.branch.str.endswith('_baseline')))
adt=rd(W/'tables/ADT_FUNCTION_TARGET_AVAILABILITY.csv')
ck('B2M 314596 not panel',adt[(adt.cohort=='GSE314596')&(adt.target=='B2M')].present.iloc[0]=='False')
ck('B2M 253902 exact alias',adt[(adt.cohort=='GSE253902')&(adt.target=='B2M')].original_feature.iloc[0]=='Beta2-microglobulin_ADT')
ck('clone not invented',set(adt.clone)=={'NOT_RECORDED_IN_FROZEN_CATALOGUES'})
for cohort in ['GSE314596','GSE253902']:
 for target in ['HLA-DR','pan-HLA-I','CD74','CD69','CD38']:ck('ADT target '+cohort+' '+target,adt[(adt.cohort==cohort)&(adt.target==target)].present.iloc[0]=='True')
for p in [W/'INDEX.html',W/'README.md',*list((W/'reports').glob('*.md'))]:
 t=p.read_text(encoding='utf-8');ck('UTF8 '+p.name,'\ufffd' not in t)
 links=re.findall(r'(?:href|src)="([^"]+)"',t) if p.suffix=='.html' else re.findall(r'\]\(([^)]+)\)',t)
 for link in links:
  if link.startswith(('http:','https:','#')):continue
  ck('link '+p.name+' '+link,(p.parent/link.split('#')[0]).is_file())
pdfqa=[]
for p in sorted((W/'figures').glob('*.pdf')):
 doc=fitz.open(p);ck('PDF one page '+p.name,len(doc)==1);page=doc[0];txt=page.get_text();ck('PDF Chinese font '+p.name,('六功能' in txt or '校正家族' in txt));ck('PDF replacement free '+p.name,'\ufffd' not in txt)
 if p.name.startswith('02'):ck('depth PDF missing states', 'NOT' in txt and 'qNA' in txt)
 # Render the actual PDF for visual inspection, not the sibling PNG.
 dest=W/'receipts'/('PDF_RENDER_'+p.stem+'.png');page.get_pixmap(matrix=fitz.Matrix(1,1),alpha=False).save(dest)
 pdfqa.append({'file':p.name,'pages':1,'width_pt':page.rect.width,'height_pt':page.rect.height,'text_chars':len(txt),'rendered_preview':dest.name})
pd.DataFrame(checks).to_csv(W/'tables/QA_CHECKS.csv',index=False,encoding='utf-8-sig')
put('receipts/NUMERIC_AND_SOURCE_QA.json',{'status':'PASS','checks':len(checks),'time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'pdf_checks':pdfqa,'visual_review':'PENDING_SEPARATE_RECEIPT','scientific_tests':0})
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print('QA_PASS',len(checks))
