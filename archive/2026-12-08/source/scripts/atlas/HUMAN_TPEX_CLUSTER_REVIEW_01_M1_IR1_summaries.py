"""I2 original-value summaries from sealed small sidecar only; no RDS, scores, or DE."""
import os,json,time,datetime,hashlib
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1';OLD=RUN.parent/'resume01'
B=RUN/'interface_revision02/staging/remote/I1/bundle'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def js(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def out(sub,name,x):
 d=x if isinstance(x,pd.DataFrame) else pd.DataFrame(x)
 with (RUN/sub/(name+'.csv')).open('x',encoding='utf-8',newline='') as f:d.to_csv(f,index=False,na_rep='NA')
def read(p):return pd.read_csv(p,float_precision='round_trip',low_memory=False)
def load():
 manifest=json.loads((B/'canonical_manifest.json').read_text(encoding='utf-8'));assert manifest['status']=='CANONICAL_EXPORT_COMPLETE'
 for x in manifest['files']:assert sha(B/x['name'])==x['sha256'] and (B/x['name']).stat().st_size==x['bytes']
 a=read(OLD/'tables/descriptive_anchor.csv');expected=read(OLD/'canonical/expected_barcodes_clusters.csv')
 a=a.set_index('barcode').loc[expected.barcode].reset_index();assert len(a)==16323 and a.barcode.is_unique
 config=json.loads((OLD/'input_config.json').read_text(encoding='utf-8'));genes=config['fixed_genes']
 raw=read(B/'canonical_cell_values.csv.gz');assert len(raw)==16323*93
 assert np.array_equal(raw.barcode.to_numpy(),np.tile(a.barcode.to_numpy(),93)) and np.array_equal(raw.gene.to_numpy(),np.repeat(genes,16323))
 matrices={layer:raw[layer].to_numpy().reshape(93,16323) for layer in ('counts','data')}
 return a,genes,matrices,config,manifest
def summary(v):
 x=v[np.isfinite(v)];n=len(x)
 return dict(n_measured=n,n_detected=int((x>0).sum()) if n else None,detection_fraction=float((x>0).mean()) if n else None,mean=float(x.mean()) if n else None,median=float(np.median(x)) if n else None,q25=float(np.quantile(x,.25)) if n else None,q75=float(np.quantile(x,.75)) if n else None)
def main():
 start=now();a,genes,m,config,manifest=load()
 js(RUN/'logs/I2_start.json',dict(time=start,pid=os.getpid(),script_sha256=sha(__file__),source_manifest_sha256=sha(B/'canonical_manifest.json'),new_RDS_reads=0,workers=1,internal_threads=1,reason='Bounded 93x16323 sidecar fits one worker; avoid duplicated arrays and output synchronization'))
 present=read(B/'feature_inventory.csv').set_index('gene');hvg=set(read(B/'HVG_full_list.csv').gene)
 assert all(np.isnan(m['counts'][i]).all()==(not bool(present.loc[g,'feature_present'])) for i,g in enumerate(genes))
 clgroups=[(dict(cluster=int(cl)),np.asarray(ix)) for cl,ix in a.groupby('cluster').groups.items()]
 unitgroups=[(dict(dataset=ds,working_unit_id=u,cluster=int(cl)),np.asarray(ix)) for (ds,u,cl),ix in a.loc[a.working_unit_id.notna()].groupby(['dataset','working_unit_id','cluster']).groups.items()]
 summaries=[];units=[]
 for groups,target in [(clgroups,summaries),(unitgroups,units)]:
  for ids,ix in groups:
   for i,g in enumerate(genes):
    for layer in ('counts','data'):
     stat=summary(m[layer][i,ix]);target.append(dict(**ids,gene=g,layer=layer,n_total=len(ix),**stat,feature_present=bool(present.loc[g,'feature_present']),status='EVALUABLE_DESCRIPTIVE' if stat['n_measured'] else 'NOT_EVALUABLE_FEATURE_ABSENT',denominator='n_measured; n_total separately preserved',readout='original_RNA_counts' if layer=='counts' else 'original_RNA_data_no_renormalization'))
 out('summaries','canonical_cluster_summary',summaries);out('summaries','canonical_unit_cluster_summary',units)
 out('tables','unknown_unit_source_coverage',a[a.working_unit_id.isna()].groupby(['dataset','sample_batch','cluster']).size().rename('n_cells').reset_index().assign(status='UNKNOWN_UNIT_NOT_DONOR'))
 oldpositive=read(OLD/'tables/historical_positive_HVG_markers.csv');returned=set(zip(oldpositive.cluster,oldpositive.gene))
 ledger=[dict(cluster=cl,gene=g,feature_present=bool(present.loc[g,'feature_present']),in_HVG=g in hvg,old_positive_returned=(cl,g) in returned,candidate_test_universe='IN_ORIGINAL_HVG_CANDIDATE_SCOPE' if g in hvg else 'OUTSIDE_ORIGINAL_HVG_CANDIDATE_SCOPE',test_evidence='07 source marker_test_features <- variable_features; actual all-gene test logs unavailable',nonreturn_interpretation='RETURNED_POSITIVE_HISTORICAL' if (cl,g) in returned else 'NOT_RETURNED_REASON_UNRESOLVED; not proof of absence or nonsignificance',source='Complete object HVG plus unchanged old3307; no DE rerun') for cl in range(11) for g in genes]
 out('tables','feature_test_ledger',ledger)
 old=read(OLD/'tables/historical_57_gene_cluster_summary.csv');dictionary=read(ROOT/'results/tables/atlas_CD8_state01_marker_program_dictionary.csv')
 ss=pd.DataFrame(summaries).set_index(['cluster','gene','layer']);checks=[]
 for p,group in dictionary.groupby('program'):
  eligible=sorted(set(group.marker)&set(old.marker));assert eligible,p
  gene=eligible[0]
  for cl in (0,6,8,10):
   orig=old[(old.cluster==cl)&(old.marker==gene)].iloc[0];cur=ss.loc[(cl,gene,'data')]
   for new,prev,factor in [('mean','average_normalized_expression',1),('median','median_normalized_expression',1),('detection_fraction','pct_cells_expressing',100)]:
    x=cur[new]*factor;y=orig[prev];delta=float(x-y)
    checks.append(dict(program=p,gene=gene,cluster=cl,metric=new,old_value=y,current_value=x,delta=delta,tolerance=1e-8,passed=bool(abs(delta)<=1e-8),unit='percentage_points' if factor==100 else 'original_RNA_data'))
 out('tables','representative_57_checks',checks)
 # Save failed arithmetic before STOP; never adjust values or old summaries.
 if not all(x['passed'] for x in checks):
  js(RUN/'logs/I2_conflict.json',dict(status='RETURN_REPRESENTATIVE_CHECK_CONFLICT',failed=[x for x in checks if not x['passed']],time=now()));raise RuntimeError('Representative original-scale arithmetic conflict; dependency branch stopped')
 pairtables=[];unitpairs=[];cellpairs=[]
 for ga,gb in config['pairs']:
  ia,ib=genes.index(ga),genes.index(gb);ca,cb=m['counts'][ia],m['counts'][ib];da,db=m['data'][ia],m['data'][ib]
  valid=np.isfinite(ca)&np.isfinite(cb);joint_data=np.isfinite(da)&np.isfinite(db)
  cellpairs.append(pd.DataFrame(dict(barcode=a.barcode,cluster=a.cluster,dataset=a.dataset,working_unit_id=a.working_unit_id,gene_a=ga,gene_b=gb,counts_a=ca,counts_b=cb,data_a=da,data_b=db,pair_measurable=valid,counts_detection_a=np.where(valid,ca>0,None),counts_detection_b=np.where(valid,cb>0,None))))
  for groups,target in [(clgroups,pairtables),(unitgroups,unitpairs)]:
   for ids,ix in groups:
    q=ix[valid[ix]];n=len(q)
    four=dict(n_both_detected=int(((ca[q]>0)&(cb[q]>0)).sum()) if n else None,n_a_only=int(((ca[q]>0)&(cb[q]==0)).sum()) if n else None,n_b_only=int(((ca[q]==0)&(cb[q]>0)).sum()) if n else None,n_neither_detected=int(((ca[q]==0)&(cb[q]==0)).sum()) if n else None)
    if n:assert sum(four.values())==n
    continuous={}
    for name,v in [('counts_a',ca),('counts_b',cb),('data_a',da),('data_b',db)]:
     v=v[q];st=summary(v)
     for metric in ('mean','median','q25','q75'):continuous[name+'_'+metric]=st[metric]
    target.append(dict(**ids,gene_a=ga,gene_b=gb,n_total=len(ix),n_pair_measured=n if n else None,**four,joint_detected_fraction=four['n_both_detected']/n if n else None,**continuous,status='EVALUABLE_TECHNICAL_DETECTION_ONLY' if n else 'NOT_EVALUABLE_FEATURE_ABSENT',definition='original counts > 0; no identity positivity, no pair AND filtering'))
 out('pairs','same_cell_pair_descriptions',pairtables);out('pairs','same_cell_pair_unit_descriptions',unitpairs)
 with (RUN/'pairs/same_cell_pair_continuous_values.csv.gz').open('xb') as f:pd.concat(cellpairs,ignore_index=True).to_csv(f,index=False,na_rep='NA',compression='gzip',float_format='%.17g')
 js(RUN/'logs/I2_receipt.json',dict(pid=os.getpid(),start=start,end=now(),cluster_summary_rows=len(summaries),unit_summary_rows=len(units),representative_checks=len(checks),representative_passed=sum(x['passed'] for x in checks),pairs=len(pairtables),unit_pairs=len(unitpairs),present_genes=int(present.feature_present.sum()),HVG_n=len(hvg),new_RDS_reads=0,science_scope='DESCRIPTIVE_ONLY_NO_NEW_SCORES_OR_DE'))
 print('I2 complete: original summaries, representative checks and 8-pair technical descriptions.')
if __name__=='__main__':main()
