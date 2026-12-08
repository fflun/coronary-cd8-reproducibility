"""Approved empty historical intersection semantics; reuse successful I2 summaries."""
import os,json
import numpy as np
import pandas as pd
from HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_summaries import ROOT,RUN,OLD,B,load,read,out,js,sha,now,summary
def main():
 start=now();a,genes,m,config,manifest=load()
 prior=[RUN/'summaries/canonical_cluster_summary.csv',RUN/'summaries/canonical_unit_cluster_summary.csv',RUN/'tables/feature_test_ledger.csv',RUN/'tables/unknown_unit_source_coverage.csv']
 before={p.relative_to(RUN).as_posix():sha(p) for p in prior}
 # Full downstream path/schema precheck before any new output; old successful files are read-only.
 planned=[RUN/'tables/representative_57_checks.csv',RUN/'pairs/same_cell_pair_descriptions.csv',RUN/'pairs/same_cell_pair_unit_descriptions.csv',RUN/'pairs/same_cell_pair_continuous_values.csv.gz',RUN/'logs/I2_resume01_receipt.json']
 assert not any(p.exists() for p in planned)
 ss=read(prior[0]);assert len(ss)==2046 and not ss.duplicated(['cluster','gene','layer']).any()
 ss=ss.set_index(['cluster','gene','layer'])
 assert set(genes)==set(ss.index.get_level_values('gene'))
 js(RUN/'logs/I2_resume01_start.json',dict(time=start,pid=os.getpid(),script_sha256=sha(__file__),reused_summary_hashes=before,empty_intersection_policy='3 programs x 4 clusters NA; not PASS; no replacement gene',new_RDS_reads=0,new_SSH=0))
 old=read(OLD/'tables/historical_57_gene_cluster_summary.csv');dictionary=read(ROOT/'results/tables/atlas_CD8_state01_marker_program_dictionary.csv');checks=[]
 for program,group in dictionary.groupby('program'):
  eligible=sorted(set(group.marker)&set(old.marker))
  for cl in (0,6,8,10):
   if not eligible:
    checks.append(dict(program=program,gene=None,cluster=cl,metric='NOT_APPLICABLE',old_value=None,current_value=None,delta=None,tolerance=1e-8,passed=None,status='NOT_EVALUABLE',reason='NO_ELIGIBLE_HISTORICAL_MARKER'))
    continue
   gene=eligible[0];orig=old[(old.cluster==cl)&(old.marker==gene)].iloc[0];cur=ss.loc[(cl,gene,'data')]
   for new,previous,factor in [('mean','average_normalized_expression',1),('median','median_normalized_expression',1),('detection_fraction','pct_cells_expressing',100)]:
    x=float(cur[new])*factor;y=float(orig[previous]);delta=x-y
    checks.append(dict(program=program,gene=gene,cluster=cl,metric=new,old_value=y,current_value=x,delta=delta,tolerance=1e-8,passed=bool(abs(delta)<=1e-8),status='EVALUABLE',reason='Same original data scale; detection expressed as percent for old-table comparison' if factor==100 else 'Same original RNA data layer'))
 out('tables','representative_57_checks',checks)
 evaluable=[x for x in checks if x['status']=='EVALUABLE'];na=[x for x in checks if x['status']=='NOT_EVALUABLE']
 assert len(evaluable)==108 and len(na)==12
 if not all(x['passed'] for x in evaluable):
  js(RUN/'logs/I2_resume01_conflict.json',dict(time=now(),failed=[x for x in evaluable if not x['passed']]));raise RuntimeError('Actual old-summary arithmetic conflict; STOP')
 clgroups=[(dict(cluster=int(cl)),np.asarray(ix)) for cl,ix in a.groupby('cluster').groups.items()]
 unitgroups=[(dict(dataset=ds,working_unit_id=u,cluster=int(cl)),np.asarray(ix)) for (ds,u,cl),ix in a.loc[a.working_unit_id.notna()].groupby(['dataset','working_unit_id','cluster']).groups.items()]
 pairtables=[];unitpairs=[];cellpairs=[]
 for ga,gb in config['pairs']:
  ia,ib=genes.index(ga),genes.index(gb);ca,cb=m['counts'][ia],m['counts'][ib];da,db=m['data'][ia],m['data'][ib]
  valid=np.isfinite(ca)&np.isfinite(cb);assert np.array_equal(valid,np.isfinite(da)&np.isfinite(db))
  cellpairs.append(pd.DataFrame(dict(barcode=a.barcode,cluster=a.cluster,dataset=a.dataset,working_unit_id=a.working_unit_id,gene_a=ga,gene_b=gb,counts_a=ca,counts_b=cb,data_a=da,data_b=db,pair_measurable=valid,counts_detection_a=np.where(valid,ca>0,None),counts_detection_b=np.where(valid,cb>0,None))))
  for groups,target in [(clgroups,pairtables),(unitgroups,unitpairs)]:
   for ids,ix in groups:
    q=ix[valid[ix]];n=len(q)
    four=dict(n_both_detected=int(((ca[q]>0)&(cb[q]>0)).sum()) if n else None,n_a_only=int(((ca[q]>0)&(cb[q]==0)).sum()) if n else None,n_b_only=int(((ca[q]==0)&(cb[q]>0)).sum()) if n else None,n_neither_detected=int(((ca[q]==0)&(cb[q]==0)).sum()) if n else None)
    if n:assert sum(four.values())==n
    continuous={}
    for name,v in [('counts_a',ca),('counts_b',cb),('data_a',da),('data_b',db)]:
     st=summary(v[q])
     for metric in ('mean','median','q25','q75'):continuous[name+'_'+metric]=st[metric]
    target.append(dict(**ids,gene_a=ga,gene_b=gb,n_total=len(ix),n_pair_measured=n if n else None,**four,joint_detected_fraction=four['n_both_detected']/n if n else None,**continuous,status='EVALUABLE_TECHNICAL_DETECTION_ONLY' if n else 'NOT_EVALUABLE_FEATURE_ABSENT',definition='original counts > 0; not identity positivity; no pair AND filter'))
 out('pairs','same_cell_pair_descriptions',pairtables);out('pairs','same_cell_pair_unit_descriptions',unitpairs)
 with planned[3].open('xb') as f:pd.concat(cellpairs,ignore_index=True).to_csv(f,index=False,na_rep='NA',compression='gzip',float_format='%.17g')
 assert all(sha(RUN/p)==v for p,v in before.items())
 js(RUN/'logs/I2_resume01_receipt.json',dict(pid=os.getpid(),start=start,end=now(),reused_files_unchanged=True,reused_hashes=before,representative_evaluable=108,representative_passed=108,representative_NOT_EVALUABLE=12,pair_cluster_rows=len(pairtables),pair_unit_rows=len(unitpairs),pair_cell_rows=16323*8,new_RDS_reads=0,new_SSH=0))
 print('I2 resume complete: 108 arithmetic checks passed, 12 historical-reference NA; pairs complete, prior summaries unchanged.')
if __name__=='__main__':main()
