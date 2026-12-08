"""Independent standard-library checks of exported numbers, not a model rerun."""
import csv, json, math, re, hashlib, statistics, sys
from pathlib import Path
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_GSE147394_NONDEFINITION_COMPETING_COMPARISON_01_v1a/run01'
TD=RUN/'tables'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
 with (TD/(name+'.csv')).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ranks(x):
 order=sorted(range(len(x)),key=lambda i:x[i]);out=[0.]*len(x);i=0
 while i<len(x):
  j=i+1
  while j<len(x) and x[order[j]]==x[order[i]]:j+=1
  for k in range(i,j):out[order[k]]=(i+j+1)/2
  i=j
 return out
def corr(x,y):return statistics.correlation(ranks(x),ranks(y))
def mean(vs):return [statistics.mean(x) for x in zip(*vs)]
def sub(x,y):return [a-b for a,b in zip(x,y)]
def sel(x,k):return [x[i] for i in k]
checks=[]
def ck(name,condition,detail):
 checks.append(dict(check=name,status='PASS' if condition else 'FAIL',detail=str(detail)))
 if not condition:
  write('independent_numeric_QA',checks);raise AssertionError((name,detail))
pre=json.loads((RUN/'inputs_pre.json').read_text(encoding='utf-8'))
post=[dict(**r,post_sha256=sha(ROOT/r['path']),same=sha(ROOT/r['path'])==r['sha256']) for r in pre]
ck('22_protected_scientific_inputs',len(post)==22 and all(r['same'] for r in post),len(post))
(RUN/'inputs_post.json').write_text(json.dumps(post,ensure_ascii=False,indent=2),encoding='utf-8')
seal=json.loads((RUN/'reference_only_seal.json').read_text(encoding='utf-8'))
ck('reference_first_seal',seal['query_effect_read'] is False and all(hashlib.md5(Path(p).read_bytes()).hexdigest()==h for p,h in seal['files'].items()),len(seal['files']))
cov=read(TD/'feature_coverage.csv');elig=[r for r in cov if r['eligible']=='TRUE'];g=[r['feature_id'] for r in elig]
ck('844_unique_universe_838_eligible',len(cov)==844 and len({r['feature_id'] for r in cov})==844 and len(g)==838,len(g))
ck('fixed_CPM_filter',all((r['eligible']=='TRUE')==(int(r['n_libraries_CPM_ge1'])>=3) for r in cov),'CPM>=1 at >=3 libraries')
sets={'FULL':list(range(len(g))),'NO_RPL_RPS_MT':[i for i,r in enumerate(elig) if not re.search(r'^RPL|^RPS|^MT-',r['submitted_symbol'])]}
ck('fixed_gene_class_removal',len(sets['NO_RPL_RPS_MT'])==746,len(sets['NO_RPL_RPS_MT']))
l=read(TD/'reference_eligible_logCPM.csv');ck('logCPM_row_order',[r['feature_id'] for r in l]==g,len(l))
L={lib:[float(r[lib]) for r in l] for lib in l[0] if lib!='feature_id'}
D={}
for a,st in [('TPEX_minus_TCM',('TPEX','TCM')),('TPEX_minus_TSCM',('TPEX','TSCM')),('TSCM_minus_TCM',('TSCM','TCM')),('TEM_minus_TCM',('TEM','TCM')),('TPEX_minus_TEM',('TPEX','TEM'))]:
 ds=['HD2','HD3','HD5'] if st[1]=='TEM' or st[0]=='TEM' else ['HD1','HD2','HD3','HD4','HD5']
 D[a]={d:sub(L[d+'_'+st[0]],L[d+'_'+st[1]]) for d in ds}
gx={x:i for i,x in enumerate(g)};e=0.
for r in read(TD/'reference_gene_contrasts.csv'):e=max(e,abs(float(r['delta_logCPM'])-D[r['axis']][r['donor']][gx[r['feature_id']]]))
ck('all_reference_deltas_from_exported_logCPM',e<1e-10,e)
Q={};P={}
for q in ['U','CplusU']:
 rows=read(TD/f'query_vectors_{q}.csv');Q[q]=[float(r['frozen_logFC']) for r in rows]
 P[q]={p:[float(r[p]) for r in rows] for p in rows[0] if p.startswith('GSE253903::')}
 original=ROOT/('results/tables/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_all_gene_effects_v1.csv' if q=='U' else 'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/workers/LOO_5/all_gene_effects.csv')
 om={r['feature_id']:float(r['logFC']) for r in read(original) if r['feature_id'] in gx}
 ck(q+'_fitted_logFC_unchanged',all(abs(Q[q][i]-om[x])<1e-12 for i,x in enumerate(g)),'all eligible genes')
 od=ROOT/('results/tables/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_patient_paired_logCPM_delta_v1.csv' if q=='U' else 'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/workers/LOO_5/patient_paired_logCPM_delta.csv')
 dm={r['feature_id']:r for r in read(od)}
 ck(q+'_six_patient_deltas_unchanged',len(P[q])==6 and all(abs(P[q][p][i]-float(dm[x][p]))<1e-12 for p in P[q] for i,x in enumerate(g)),'no refit')
def axis(a,s):return {d:sel(v,sets[s]) for d,v in D[a].items()}
errors={};nchecked={}
def eq(table,actual,expected):
 errors[table]=max(errors.get(table,0),abs(actual-expected));nchecked[table]=nchecked.get(table,0)+1
for r in read(TD/'query_axis_summary.csv'):
 x=sel(Q[r['query']],sets[r['gene_set']]);y=mean(axis(r['axis'],r['gene_set']).values());eq('axis_summary',corr(x,y),float(r['rho']))
 nz=[(a,b) for a,b in zip(x,y) if a!=0 and b!=0];eq('sign_agreement',sum(a*b>0 for a,b in nz)/len(nz),float(r['direction_agreement']))
for r in read(TD/'reference_axis_coherence.csv'):
 a=axis(r['axis'],r['gene_set']);eq('reference_coherence',corr(a[r['donor']],mean(v for d,v in a.items() if d!=r['donor'])),float(r['rho']))
for r in read(TD/'patient_by_donor.csv'):
 eq('patient_donor_grid',corr(sel(P[r['query']][r['patient']],sets[r['gene_set']]),axis(r['axis'],r['gene_set'])[r['donor']]),float(r['rho']))
for r in read(TD/'individual_direction.csv'):
 a=axis(r['axis'],r['gene_set']);k=sets[r['gene_set']]
 x,y=(sel(Q[r['query']],k),a[r['unit']]) if r['unit_type'].startswith('REFERENCE') else (sel(P[r['query']][r['unit']],k),mean(a.values()))
 eq('individual_direction',corr(x,y),float(r['rho']))
for r in read(TD/'leave_one_out_descriptive.csv'):
 a=axis(r['axis'],r['gene_set']);k=sets[r['gene_set']]
 x,y=(sel(Q[r['query']],k),mean(v for d,v in a.items() if d!=r['omitted'])) if r['type'].startswith('REFERENCE') else (mean(sel(v,k) for p,v in P[r['query']].items() if p!=r['omitted']),mean(a.values()))
 eq('LOO_descriptive',corr(x,y),float(r['rho']))
for r in read(TD/'common3_axis_competition.csv'):
 k=sets[r['gene_set']];a=axis('TPEX_minus_TCM',r['gene_set']);b=axis('TEM_minus_TCM',r['gene_set']);ds=['HD2','HD3','HD5'];unit=r['unit'];typ=r['unit_type'];q=r['query']
 if typ=='FROZEN_FITTED_QUERY':v=sel(Q[q],k);x=mean(a[d] for d in ds);y=mean(b[d] for d in ds)
 elif typ=='REFERENCE_DONOR':v=sel(Q[q],k);x=a[unit];y=b[unit]
 elif typ=='QUERY_PATIENT':v=sel(P[q][unit],k);x=mean(a[d] for d in ds);y=mean(b[d] for d in ds)
 else:p,d=unit.split('|');v=sel(P[q][p],k);x=a[d];y=b[d]
 r1,r2=corr(v,x),corr(v,y)
 for col,val in [('rho_TPEX3',r1),('rho_TEM3',r2),('Delta_rho',r1-r2),('rho_TPEX_minus_TEM',corr(v,sub(x,y)))]:eq('common3_'+col,val,float(r[col]))
for t,err in errors.items():ck(t+'_independent_rank_recalculation',err<1e-10,f'n={nchecked[t]}; max_abs_error={err:.3g}')
ck('19_annotations_not_feature_selection',len(read(TD/'report19_annotations_only.csv'))==19,'main genes 838; all 19 retained as annotations')
ck('one_successful_scientific_run',len(list(RUN.glob('analysis*.exit.json')))==1 and json.loads((RUN/'analysis.exit.json').read_text(encoding='utf-8'))['exit_code']==0,'no scientific rerun')
write('independent_numeric_QA',checks)
out=dict(utc=datetime.now(timezone.utc).isoformat(),status='PASS',checks=len(checks),max_errors=errors,n_rechecked=nchecked,independence='Independent implementation in Python standard library; same controller, not a separate reviewer',packages='Python standard library only')
(RUN/'independent_numeric_QA.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2))
