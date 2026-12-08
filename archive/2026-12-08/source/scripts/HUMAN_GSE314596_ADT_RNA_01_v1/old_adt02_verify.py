from pathlib import Path
import pandas as pd,numpy as np,json,math,hashlib,itertools,fitz
root=Path('C:/Users/CYZ20/Documents/单细胞测序');run=root/'results/HUMAN_CD8_ADT_CAI_02_v1';td=run/'tables';qa=run/'checks';qa.mkdir(exist_ok=True)
c=json.loads((run/'config.json').read_text(encoding='utf-8'));cells=pd.read_csv(td/'cell_values_scores.csv.gz');labs=pd.read_csv(td/'cell_labels_all_schemes.csv.gz');gates=pd.read_csv(td/'patient_gates.csv');st=pd.read_csv(td/'cell_Wilcoxon_all_comparisons.csv');pt=pd.read_csv(td/'patient_paired_t_all_comparisons.csv');th=pd.read_csv(td/'thresholds_qualified.csv')
checks=[]
def ck(name,passed,detail=''):
 checks.append(dict(check=name,passed=bool(passed),detail=str(detail)))
 if not passed:raise AssertionError(name+': '+str(detail))
ck('target1326_unique',len(cells)==1326 and cells.cell_key.is_unique)
ck('six_patient_counts',cells.groupby('patient').size().reindex(c['patients']).tolist()==c['expected'])
ck('all_fixed_schemes',set(labs.scheme)==set(c['schemes']) and len(labs)==1326*9*2)
ck('every_cell_exactly_once_per_scheme_grouping',not labs.duplicated(['cell_key','scheme','grouping']).any())
data=labs.merge(cells,on=['cell_key','patient'],validate='many_to_one');cache={(s,g):d for (s,g),d in data.groupby(['scheme','grouping'])}
for r in gates.itertuples():
 d=cells[cells.patient==r.patient];x=d.ADT_CLR_PD1.to_numpy();y=d.ADT_CLR_CD127.to_numpy()
 for gr in ['binary4','three_level6']:
  lab=labs[(labs.patient==r.patient)&(labs.scheme==r.scheme)&(labs.grouping==gr)].set_index('cell_key').loc[d.cell_key,'phenotype'].to_numpy()
  if not np.isfinite(r.PD1_lower) or not np.isfinite(r.CD127_gate) or (gr=='three_level6' and not np.isfinite(r.PD1_upper)):new=np.repeat('UNRESOLVED',len(d))
  else:
   a=np.where(x<=r.PD1_lower,'PD1low',np.where(x<=r.PD1_upper,'PD1int','PD1high') if gr=='three_level6' else 'PD1expr')
   new=np.char.add(a,np.where(y<=r.CD127_gate,'_CD127low','_CD127high'))
  ck('label_'+r.patient+'_'+r.scheme+'_'+gr,np.array_equal(new,lab))
# Independent rank-sum arithmetic, including ties and R continuity correction.
wd=[]
for r in st.itertuples():
 d=cache[(r.scheme,r.grouping)];a=d.loc[d.phenotype==r.group1,r.feature].dropna().to_numpy();b=d.loc[d.phenotype==r.group2,r.feature].dropna().to_numpy()
 assert len(a)==r.n1 and len(b)==r.n2
 if not len(a) or not len(b):continue
 v=np.r_[a,b];ranks=pd.Series(v).rank(method='average').to_numpy();u=ranks[:len(a)].sum()-len(a)*(len(a)+1)/2
 n=len(v);freq=np.unique(v,return_counts=True)[1];sig=math.sqrt(len(a)*len(b)/12*((n+1)-sum(freq.astype(float)**3-freq)/(n*(n-1))))
 if sig>0:
  centered=u-len(a)*len(b)/2;z=(centered-.5*np.sign(centered))/sig;p=math.erfc(abs(z)/math.sqrt(2));wd.append((abs(u-r.W),abs(p-r.p)))
 else:ck('zero_variance_wilcoxon_NA',not np.isfinite(r.p))
ck('all_cell_W_rank_and_p_independent',np.max(wd,axis=0)[0]<1e-8 and np.max(wd,axis=0)[1]<1e-10,np.max(wd,axis=0))
# Independent paired arithmetic and t tail via Gauss-Legendre integration, no R t.test reuse.
nodes,weights=np.polynomial.legendre.leggauss(80)
tcrit={1:12.706204736432095,2:4.302652729696142,3:3.182446305284263,4:2.7764451051977987,5:2.570581835636314}
errs=[]
for r in pt.itertuples():
 d=cache[(r.scheme,r.grouping)];aa=d[d.phenotype==r.group1].groupby('patient')[r.feature].mean();bb=d[d.phenotype==r.group2].groupby('patient')[r.feature].mean();delta=(aa-bb).dropna().to_numpy();n=len(delta)
 assert n==r.n_evaluable and (delta>0).sum()==r.n_positive and (delta<0).sum()==r.n_negative
 if n>=2 and np.std(delta,ddof=1)>0:
  mu=delta.mean();se=delta.std(ddof=1)/math.sqrt(n);t=mu/se;df=n-1;lo=math.atan(abs(t)/math.sqrt(df));hi=math.pi/2;xx=(nodes+1)*(hi-lo)/2+lo
  p=2*math.gamma((df+1)/2)/(math.sqrt(math.pi)*math.gamma(df/2))*float(np.dot(weights,np.cos(xx)**(df-1)))*(hi-lo)/2
  errs.append([abs(mu-r.paired_mean_diff),abs(t-r.t),abs(p-r.p),abs(mu-tcrit[df]*se-r.CI_low),abs(mu+tcrit[df]*se-r.CI_high)])
 else:assert not np.isfinite(r.p)
ck('all_patient_means_t_CI_p_independent',np.max(errs)<1e-8,np.max(errs,axis=0))
def bh(v):
 a=np.asarray(v);ok=np.isfinite(a);x=a[ok];order=np.argsort(x);s=x[order];out=np.minimum.accumulate((s*len(x)/np.arange(1,len(x)+1))[::-1])[::-1];res=np.empty_like(x);res[order]=np.minimum(out,1);return res,a[ok]
for name,df in [('cell',st),('patient',pt)]:
 calc,_=bh(df.p);obs=df.loc[df.p.notna(),'p_BH'].to_numpy();ck(name+'_global_BH_independent',np.max(abs(calc-obs))<1e-10,np.max(abs(calc-obs)))
# Non-isotype CLR and count pairing were independently checked against raw matrices in patient receipts.
for p in c['patients']:
 r=json.loads((run/'patients'/p/'complete.json').read_text());ck(p+'_raw_RNA_ADT_CLR_barcode_checks',all(r[k] for k in ['raw_ADT_exact','raw_RNA_total_exact','CLR_exact','barcode_exact']) and r['old_score_max_abs_diff']<1e-12)
for row in json.loads((run/'input_manifest_pre.json').read_text(encoding='utf-8')):
 p=Path(row['path']);
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 ck('input_unchanged_'+p.name,h==row['sha256'] and p.stat().st_size==row['bytes'])
lev3=['PD1low_CD127low','PD1low_CD127high','PD1int_CD127low','PD1int_CD127high','PD1high_CD127low','PD1high_CD127high'];lev2=['PD1low_CD127low','PD1low_CD127high','PD1expr_CD127low','PD1expr_CD127high']
counts=[]
for (s,g,p),d in labs.groupby(['scheme','grouping','patient']):
 for v in (lev3 if g=='three_level6' else lev2)+['UNRESOLVED']:
  n=int((d.phenotype==v).sum());counts.append(dict(patient=p,scheme=s,grouping=g,phenotype=v,n=n,denominator=len(d),proportion=n/len(d)))
pd.DataFrame(counts).to_csv(td/'patient_counts_zero_complete.csv',index=False)
nomam=data.groupby(['scheme','grouping','patient','phenotype','anchor']).size().rename('n').reset_index();nomam.to_csv(td/'NOMAM_overlap_counts.csv',index=False)
tech=[]
for p,d in cells.groupby('patient'):
 for m in c['core_ADT']:
  a=d['ADT_CLR_'+m];b=d['RNA_log_'+m]
  for target,v in [('paired_RNA',b),('median_raw_log_isotype',d.median_log1p_9_isotypes),('nonisotype_ADT_UMI',d.nonisotype_ADT_UMI)]:
   tech.append(dict(patient=p,marker=m,target=target,n=len(d),rho=a.rank().corr(v.rank()),description='descriptive Spearman only'))
pd.DataFrame(tech).to_csv(td/'paired_RNA_technical_correlations.csv',index=False)
pdfs=[]
for p in sorted((run/'figures').glob('*.pdf')):
 doc=fitz.open(p);ck(p.name+'_readable',len(doc)>0);pdfs.append(dict(path=p.name,pages=len(doc),bytes=p.stat().st_size))
 page=7 if p.name.startswith(('04_','05_','07_')) else 0
 if page<len(doc):doc[page].get_pixmap(matrix=fitz.Matrix(1.2,1.2)).save(qa/(p.stem+'_QA.png'))
pd.DataFrame(pdfs).to_csv(qa/'figure_pages.csv',index=False)
pd.DataFrame(checks).to_csv(qa/'independent_verification.csv',index=False)
result=dict(status='PASS',checks=len(checks),all_input_hashes_unchanged=True,independent_cell_tests=len(wd),independent_patient_tests=len(errs),max_Wilcoxon_errors=np.max(wd,axis=0).tolist(),max_patient_errors=np.max(errs,axis=0).tolist(),pdf_pages=sum(p['pages'] for p in pdfs))
(run/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))
