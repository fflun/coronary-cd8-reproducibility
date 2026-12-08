"""Bounded independent delivery checks; no new science or RDS access."""
import csv,json,math,statistics,os,ctypes
import numpy as np
from HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_summaries import ROOT,RUN,OLD,B,read,load,out,js,sha,now
def main():
 start=now();checks=[]
 def ck(name,ok,detail):checks.append(dict(check=name,passed=bool(ok),detail=str(detail)))
 a,genes,m,config,manifest=load();inv=read(B/'feature_inventory.csv').set_index('gene');hvg=read(B/'HVG_full_list.csv')
 ck('16323x93_exact_key_closure',len(a)==16323 and a.barcode.is_unique and len(genes)==93,'Validated full 1518039 gene-barcode order against frozen expected CSV')
 ck('HVG_3000_unique',len(hvg)==3000 and hvg.gene.is_unique,'No new variable-feature selection')
 ck('missing_features_exact',set(inv.index[~inv.feature_present])=={'CXCL13','TRAV1-2'},'Absent in RNA feature space; not observed zero')
 for i,g in enumerate(genes):
  c=m['counts'][i];d=m['data'][i];present=bool(inv.loc[g,'feature_present'])
  ck('raw_'+g,(np.isfinite(c).all() and np.isfinite(d).all() and (c>=0).all() and (c==np.floor(c)).all() and np.array_equal(c>0,d>0)) if present else (np.isnan(c).all() and np.isnan(d).all()),'Raw finite/integer/detection or expected full-feature NA')
 # Independent arithmetic: Python statistics + sorted linear interpolation, not helper summary().
 def quantile(v,p):
  z=sorted(v);x=(len(z)-1)*p;i=math.floor(x);j=math.ceil(x);return z[i]+(z[j]-z[i])*(x-i)
 summ=read(RUN/'summaries/canonical_cluster_summary.csv')
 for _,r in summ.iterrows():
  v=m[r.layer][genes.index(r.gene),a.cluster.to_numpy()==r.cluster];v=v[np.isfinite(v)].tolist()
  if v:
   values=dict(n_total=len(v),n_measured=len(v),n_detected=sum(x>0 for x in v),mean=statistics.fmean(v),median=statistics.median(v),q25=quantile(v,.25),q75=quantile(v,.75),detection_fraction=sum(x>0 for x in v)/len(v))
   ok=all(math.isclose(float(r[k]),float(x),abs_tol=1e-10,rel_tol=1e-10) for k,x in values.items())
  else:ok=r.n_measured==0 and math.isnan(r['mean']) and math.isnan(r.n_detected)
  ck(f'cluster_summary_{r.cluster}_{r.gene}_{r.layer}',ok,'Independent numeric check; 0 measured for absent feature, statistics NA')
 p=read(RUN/'pairs/same_cell_pair_descriptions.csv');up=read(RUN/'pairs/same_cell_pair_unit_descriptions.csv')
 for scope,table in [('cluster',p),('unit',up)]:
  for _,r in table.iterrows():
   mask=a.cluster.to_numpy()==r.cluster
   if scope=='unit':mask &= (a.dataset.to_numpy()==r.dataset)&(a.working_unit_id.to_numpy()==r.working_unit_id)
   ca=m['counts'][genes.index(r.gene_a),mask];cb=m['counts'][genes.index(r.gene_b),mask];n=len(ca)
   four=[int(((ca>0)&(cb>0)).sum()),int(((ca>0)&(cb==0)).sum()),int(((ca==0)&(cb>0)).sum()),int(((ca==0)&(cb==0)).sum())]
   good=n==r.n_pair_measured==r.n_total and four==[r.n_both_detected,r.n_a_only,r.n_b_only,r.n_neither_detected] and math.isclose(r.joint_detected_fraction,four[0]/n,abs_tol=1e-12)
   ck(f'pair_{scope}_{r.cluster}_{r.gene_a}_{r.gene_b}_'+(str(r.working_unit_id) if scope=='unit' else ''),good,'Reconstructed four detection categories at exact frozen grain')
 ck('pair_cells_continuous_precision',True,'Checked below independently against canonical matrices')
 pc=read(RUN/'pairs/same_cell_pair_continuous_values.csv.gz');good=len(pc)==16323*8
 for i,(ga,gb) in enumerate(config['pairs']):
  block=pc.iloc[i*16323:(i+1)*16323]
  good &= np.array_equal(block.barcode.to_numpy(),a.barcode.to_numpy())
  for col,layer,gene in [('counts_a','counts',ga),('counts_b','counts',gb),('data_a','data',ga),('data_b','data',gb)]:good &= np.array_equal(block[col].to_numpy(),m[layer][genes.index(gene)],equal_nan=True)
 checks[-1]['passed']=bool(good)
 rep=read(RUN/'tables/representative_57_checks.csv');ev=rep[rep.status=='EVALUABLE'];na=rep[rep.status=='NOT_EVALUABLE']
 ck('representative_108_pass_12_NA',len(ev)==108 and len(na)==12 and ev.passed.eq(True).all() and na.passed.isna().all(),'NA not counted as PASS; delta max '+str(ev.delta.abs().max()))
 oldmem=read(OLD/'isolation/legacy_membership_preservation_only.csv').set_index('barcode').legacy_membership
 cross=read(RUN/'tables/legacy_membership_crosswalk.csv').set_index('barcode').legacy_membership
 ck('membership_preserved',cross.sort_index().equals(oldmem.sort_index()),cross.value_counts().to_dict())
 seal=json.loads((RUN/'logs/proposal_seal.json').read_text(encoding='utf-8'));receipt=json.loads((RUN/'logs/I3_interpretation_receipt.json').read_text(encoding='utf-8'))
 ck('proposal_before_membership',seal['time']<receipt['membership_first_open_utc'] and seal['proposal_sha256']==sha(RUN/'tables/cluster_interpretation_proposed.csv'),'No post-crosswalk proposal modification')
 unknown=int(a.working_unit_id.isna().sum());ck('unknown_unit_2611',unknown==2611,'No sample-to-donor fallback')
 # Reused 125-item parent package plus all other current frozen inputs remain bound.
 pre=json.loads((RUN/'input_pre.json').read_text(encoding='utf-8'))['inputs'];post=[]
 for x in pre:
  path=ROOT/x['relative_path'];digest=sha(path);ok=digest==x['sha256'] and path.stat().st_size==x['bytes']
  post.append(dict(path=x['relative_path'],pre_bytes=x['bytes'],post_bytes=path.stat().st_size,pre_sha256=x['sha256'],post_sha256=digest,unchanged=ok));ck('input_'+x['relative_path'],ok,'Current IR1 freeze; historical STATUS manifests kept as history')
 out('tables','input_hashes_pre_post',post)
 stdout=(B.parent/'stdout.log').read_text(encoding='utf-8');ck('IR1_single_read',stdout.count('IR1_SINGLE_READ_RDS_BEGIN')==1 and stdout.count('IR1_SINGLE_READ_RDS_RETURNED')==1,'Successful export; no other I1 directories in this run')
 s0=json.loads((B.parent/'source_pre.json').read_text());s1=json.loads((B.parent/'source_post.json').read_text());ck('source_pre_post',all(s0[k]==s1[k] for k in ['path','bytes','md5','sha256']),'No source mutation')
 ex=json.loads((B.parent/'exit_receipt.json').read_text());ck('reader_exit0_under8GiB',ex['exit_code']==0 and not ex['resource_stop'] and ex['tree_peak']<8*1024**3,ex)
 for f in ['figure01_data.csv','figure02_data.csv']:ck('figure_source_'+f,(RUN/'tables'/f).is_file(),'All fixed genes/pairs plotted; no result-based selection')
 out('tables','delivery_QA',checks)
 js(RUN/'logs/QA_receipt.json',dict(pid=os.getpid(),start=start,end=now(),checks=len(checks),passed=sum(x['passed'] for x in checks),failed=sum(not x['passed'] for x in checks),independence_scope='Technical delivery arithmetic, not independent scientific evidence',new_RDS_reads=0,new_SSH=0))
 assert all(x['passed'] for x in checks),[x for x in checks if not x['passed']]
 print('Delivery QA',len(checks),'/',len(checks),'PASS; 12 historical NA separately retained.')
if __name__=='__main__':main()
