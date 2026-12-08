"""Independent arithmetic check of fixed outputs, using NumPy not the R helpers."""
from pathlib import Path
import csv,gzip,json,math,numpy as np
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_v1/bashore_context'
OLD=ROOT/'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients'
def read(p):
 op=gzip.open if p.suffix=='.gz' else open
 with op(p,'rt',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def rank(a):
 order=sorted(range(len(a)),key=lambda i:a[i]);r=np.zeros(len(a));i=0
 while i<len(order):
  j=i+1
  while j<len(order) and a[order[j]]==a[order[i]]:j+=1
  for k in order[i:j]:r[k]=(i+1+j)/2
  i=j
 return r
def corr(a,b):
 if np.std(a)<1e-10 or np.std(b)<1e-10:return float('nan')
 a=a-a.mean();b=b-b.mean();return float(a@b/math.sqrt(float(a@a)*float(b@b)))
checks=[];errors=[]
def close(label,a,b,tol=1e-10):
 a=float(a);b=float(b);ok=(math.isnan(a) and math.isnan(b)) or abs(a-b)<tol
 checks.append(ok)
 if not ok:errors.append(dict(check=label,a=a,b=b))
effect=read(OUT/'all_patient_effects.csv');bykey={(r['patient'],r['gene'],r['axis']):r for r in effect}
for p in sorted(OUT.glob('carotid_*/fixed19_counts_coordinates.csv')):
 c=read(p);pat=p.parent.name
 gene_map=read(p.parent/'gene_id_map.csv');numbered=[str(i) for i in range(1,20)]
 assert all(k in c[0] for k in numbered) and len(gene_map)==19
 rename=dict(zip(numbered,[g['gene'] for g in gene_map]))
 c=[{rename.get(k,k):v for k,v in r.items()} for r in c]
 named=p.with_name('fixed19_counts_coordinates_named.csv')
 with named.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(c[0]));w.writeheader();w.writerows(c)
 d={r['cell_key']:r for r in read(OLD/pat/'cell_RNA_ADT_evidence.csv.gz') if r['L_clear_working']=='TRUE'}
 assert set(d)=={r['cell_key'] for r in c}
 old=[d[r['cell_key']] for r in c];n=len(c)
 ra=np.array([float(r['ADT_CLR_CD45RA']) for r in old]);ro=np.array([float(r['ADT_CLR_CD45RO']) for r in old]);cc=np.array([float(r['ADT_CLR_CCR7']) for r in old])
 axes={'RO_relative_to_RA':(rank(ro)-rank(ra))/n,'CCR7':cc}
 umi=np.array([float(r['RNA_UMI']) for r in c]);adt=np.array([float(r['ADT_UMI']) for r in c])
 Z=np.column_stack([np.ones(n),rank(np.log1p(umi)),rank(np.log1p(adt))]);assert np.linalg.matrix_rank(Z)==3
 for axis,x in axes.items():
  for i,r in enumerate(c):close('coordinate',x[i],r[axis])
  for gene in [k for k in c[0] if k not in {'cell_key','patient','RNA_UMI','ADT_UMI','RO_relative_to_RA','CCR7'}]:
   y=np.array([math.log1p(10000*float(r[gene])/float(r['RNA_UMI'])) for r in c]);key=(pat,gene,axis);e=bykey[key]
   rx=rank(x);ry=rank(y)
   close('rho',corr(rx,ry),e['rho'])
   ex=rx-Z@np.linalg.lstsq(Z,rx,rcond=None)[0];ey=ry-Z@np.linalg.lstsq(Z,ry,rcond=None)[0]
   close('partial',corr(ex,ey),e['rho_depth'])
   close('detected',sum(float(r[gene])>0 for r in c),e['n_detected'])
for r in read(OUT/'all19_summary.csv'):
 vals=[float(e[r['scale']]) for e in effect if e['gene']==r['gene'] and e['axis']==r['axis']]
 assert len(vals)==6 and all(math.isfinite(v) for v in vals)
 avg=sum(vals)/6;sd=math.sqrt(sum((v-avg)**2 for v in vals)/5);h=2.570581835636305*sd/math.sqrt(6)
 close('mean',avg,r['mean_rho']);close('CI_low',avg-h,r['CI_low']);close('CI_high',avg+h,r['CI_high'])
for r in read(OUT/'leave_one_patient.csv'):
 vals=[float(e[r['scale']]) for e in effect if e['gene']==r['gene'] and e['axis']==r['axis'] and e['patient']!=r['omitted']]
 close('LODO',sum(vals)/5,r['mean_rho'])
result=dict(status='PASS' if all(checks) else 'FAIL',checks=len(checks),failures=errors,numpy=np.__version__,export_header_repair='R Matrix Market extraction lacked gene dimnames; old numbered exports retained; named copies use exact frozen gene_id_map order; numerical results unchanged',scope='Coordinate reconstruction from old frozen CLR and new exported integer counts; correlations and summaries independently implemented; no second source-matrix parse',new_scientific_endpoints=False)
(OUT/'independent_arithmetic_receipt.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result));assert all(checks)
