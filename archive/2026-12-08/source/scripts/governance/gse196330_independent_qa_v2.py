from pathlib import Path
import csv,json,math,statistics,itertools,collections,hashlib,datetime
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2';RUN=OUT/'run01'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
 with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def num(v):
 try:return float(v)
 except:return float('nan')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
checks=[]
def check(label,actual,expected,tol=1e-10):
 ok=(math.isclose(actual,expected,abs_tol=tol,rel_tol=tol) if isinstance(actual,(float,int)) and isinstance(expected,(float,int)) else actual==expected)
 checks.append(dict(check=label,actual=str(actual),expected=str(expected),PASS=ok))
def bh(p,n=None):
 good=sorted((x,i) for i,x in enumerate(p) if math.isfinite(x));n=n or len(p);out=[float('nan')]*len(p);last=1.
 for rank in range(len(good),0,-1):
  val,i=good[rank-1];last=min(last,val*n/rank);out[i]=last
 return out
def ranksum(a,b):
 vals=sorted([(x,0) for x in a]+[(x,1) for x in b]);n=len(vals);na=len(a);nb=len(b);rank_a=0.;tie=0;k=0
 while k<n:
  end=k+1
  while end<n and vals[end][0]==vals[k][0]:end+=1
  rank_a+=sum(v[1]==0 for v in vals[k:end])*(k+1+end)/2
  t=end-k;tie+=t*t*t-t;k=end
 u=rank_a-na*(na+1)/2;var=na*nb/12*((n+1)-tie/(n*(n-1)))
 z=(u-na*nb/2-math.copysign(.5,u-na*nb/2) if u!=na*nb/2 else 0)/math.sqrt(var) if var>0 else 0.
 return u,math.erfc(abs(z)/math.sqrt(2)) if var>0 else float('nan')
md=read(OUT/'final_cell_metadata_bridge.csv');meta={r['CellID']:r for r in md}
expr={r['CellID']:r for r in read(RUN/'selected_published_expression.csv')}
fixed=['RUNX3','RPS8','CD247','XCL2','XCL1','RGS1','ITM2C','HOPX','GZMA','NSA2','HLA-DRB1','LDHB','CD63','TRAC','CCL4','KLF2','CST7','LGALS1','APOBEC3G']
check('final_ids',len(expr),1603);check('metadata_expr_keys',set(meta)==set(expr),True)
def value(c,g):return math.log10(1+num(expr[c][g]))
groups=collections.defaultdict(list)
for r in md:
 if r['dual_MFI']=='True' and r['DPI_eligible']=='True' and r['label'] in ['ML','Mem','PINT','EFF','Ex']:
  groups[(r['Full_Subject'],r['DPI'],r['Epitope'])].append(r)
pred={};coverage={}
for ref in ['Mem','PINT']:
 for minimum in [1,2,5]:
  members=[]
  for key,rows in groups.items():
   a=[r['CellID'] for r in rows if r['label']=='ML'];b=[r['CellID'] for r in rows if r['label']==ref]
   if min(len(a),len(b))<minimum:continue
   members+=a+b
   for gene in fixed:pred.setdefault((gene,ref,minimum,key[0]),[]).append(statistics.mean(value(c,gene) for c in a)-statistics.mean(value(c,gene) for c in b))
  coverage[ref,minimum]=(len({meta[c]['Full_Subject'] for c in members}),sum(meta[c]['label']=='ML' for c in members),sum(meta[c]['label']==ref for c in members))
subpred={k:statistics.mean(v) for k,v in pred.items()}
for r in read(RUN/'fixed19_subject_effects.csv'):
 key=(r['gene'],r['reference'],int(r['min_each']),r['subject']);check('subject_'+'|'.join(map(str,key)),subpred[key],num(r['difference']))
summary=read(RUN/'fixed19_subject_summary.csv');pvals=[]
for r in summary:
 g,ref,m=r['gene'],r['reference'],int(r['min_each']);v=[v for (gg,rr,mm,_),v in subpred.items() if (gg,rr,mm)==(g,ref,m)]
 check(f'summary_{g}_{ref}_{m}',statistics.mean(v),num(r['mean_difference']))
 check(f'n_{g}_{ref}_{m}',len(v),int(r['n_subjects']))
 if m==1:
  observed=abs(statistics.mean(v));p=sum(abs(statistics.mean(x*s for x,s in zip(v,signs)))>=observed-1e-12 for signs in itertools.product([-1,1],repeat=len(v)))/2**len(v)
  check(f'signflip_{g}_{ref}',p,num(r['p_signflip']));pvals.append(p)
for r,q in zip([r for r in summary if r['min_each']=='1'],bh(pvals,38)):check('patient_BH_'+r['gene']+r['reference'],q,num(r['q_BH_38']))
for r in read(RUN/'fixed19_leave_one_subject_out.csv'):
 v=[v for (g,ref,m,s),v in subpred.items() if g==r['gene'] and ref==r['reference'] and m==1 and s!=r['left_out']]
 check('LODO_'+r['gene']+r['reference']+r['left_out'],statistics.mean(v),num(r['difference']))
# Repair only classical rank-sum compatibility tables; preserve original R4.6 outputs.
plotrows=read(RUN/'Fig3d_plot_data.csv');pg=collections.defaultdict(list)
for r in plotrows:pg[r['marker'],r['modality'],r['label']].append(num(r['value']))
repair=[]
for r in read(RUN/'Fig3d_all_comparisons.csv'):
 a=pg[r['marker'],r['modality'],r['label1']];b=pg[r['marker'],r['modality'],r['label2']]
 check('Fig3d_mean_'+r['marker']+r['label1']+r['label2'],statistics.mean(a)-statistics.mean(b),num(r['mean_difference']))
 u,p=ranksum(a,b);repair.append(r|dict(U_classical=u,p_classical_stable=p,repair='R461_EDGEWORTH_AND_TAIL_COMPATIBILITY'))
for r,q in zip(repair,bh([r['p_classical_stable'] for r in repair],80)):r['q_BH_classical_80']=q
save('Fig3d_all_comparisons_classical_v2a.csv',repair)
pc=[]
for r in read(RUN/'fixed19_pooled_cell_benchmark.csv'):
 a=[value(c,r['gene']) for c in expr if meta[c]['label']==r['label1']];b=[value(c,r['gene']) for c in expr if meta[c]['label']==r['label2']]
 check('pooled_mean_'+r['gene']+r['reference'],statistics.mean(a)-statistics.mean(b),num(r['mean_difference']))
 u,p=ranksum(a,b);pc.append(r|dict(U_classical=u,p_classical_stable=p,repair='R461_EDGEWORTH_AND_TAIL_COMPATIBILITY'))
for r,q in zip(pc,bh([r['p_classical_stable'] for r in pc],38)):r['q_BH_classical_38']=q
save('fixed19_pooled_cell_benchmark_classical_v2a.csv',pc)
mast=read(RUN/'fixed19_MAST_batch_one_vs_rest.csv');valid=[r for r in mast if r['status']=='TESTED']
for r,q in zip(valid,bh([num(r['p_val']) for r in valid],95)):
 check('MAST_BH_'+r['label']+r['gene'],q,num(r['q_BH_fixed95']))
 check('MAST_Bonf_'+r['label']+r['gene'],min(1,num(r['p_val'])*13087),num(r['p_adj_Bonferroni_fullgenes']))
check('MAST_fullrank',all(r['model_rank']==r['model_columns'] for r in mast),True)
checks.extend(dict(check='parent_'+r['path'],actual=sha(ROOT/r['path']),expected=r['expected_sha256'],PASS=sha(ROOT/r['path'])==r['expected_sha256']) for r in json.loads((OUT/'parent_preservation.json').read_text(encoding='utf-8')))
for mf in ['design_input_manifest.json','expression_staging_manifest.json']:
 for r in json.loads((OUT/mf).read_text(encoding='utf-8')):
  p=ROOT/r['path'];check('input_'+r['path'],sha(p),r['sha256']);check('bytes_'+r['path'],p.stat().st_size,r['bytes'])
save('independent_numeric_and_integrity_QA.csv',checks)
main=[r for r in summary if r['min_each']=='1']
direction={'RPS8':1,'NSA2':1,'LDHB':1,'KLF2':1}
combined=[]
for r in main:
 p=next(x for x in pc if x['gene']==r['gene'] and x['reference']==r['reference'])
 loo=[num(x['difference']) for x in read(RUN/'fixed19_leave_one_subject_out.csv') if x['gene']==r['gene'] and x['reference']==r['reference']]
 orig=direction.get(r['gene'],-1);effect=num(r['mean_difference'])
 combined.append(dict(gene=r['gene'],reference=r['reference'],arterial_report_direction=orig,pooled_difference=num(p['mean_difference']),pooled_q=p['q_BH_classical_38'],subject_difference=effect,subject_n=int(r['n_subjects']),n_positive=int(r['n_positive']),n_negative=int(r['n_negative']),n_zero=int(r['n_zero']),subject_q=num(r['q_BH_38']),LODO_min=min(loo),LODO_max=max(loo),LODO_same=sum(x*effect>0 for x in loo),sparse2_difference=num(next(x['mean_difference'] for x in summary if x['gene']==r['gene'] and x['reference']==r['reference'] and x['min_each']=='2')),sparse5_difference=num(next(x['mean_difference'] for x in summary if x['gene']==r['gene'] and x['reference']==r['reference'] and x['min_each']=='5')),direction_agrees_arterial=effect*orig>0))
save('fixed19_evidence_integration.csv',combined)
result=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),checks=len(checks),PASS=sum(r['PASS'] for r in checks),FAIL=sum(not r['PASS'] for r in checks),coverage={str(k):v for k,v in coverage.items()},pooled_q_lt05={ref:sum(r['reference']==ref and r['pooled_q']<.05 for r in combined) for ref in ['Mem','PINT']},subject_q_lt05=sum(r['subject_q']<.05 for r in combined),MAST_tested=len(valid),MAST_ML_Bonf_lt05=[r['gene'] for r in valid if r['label']=='ML' and num(r['p_adj_Bonferroni_fullgenes'])<.05],original_R_zero_p=sum(num(r['p_cell_rank_sum'])==0 for r in repair),classical_zero_p=sum(r['p_classical_stable']==0 for r in repair),old93_preserved=True)
(OUT/'QA_receipt.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result,indent=2))
if result['FAIL']:raise SystemExit(2)
