from common import *
import sys,itertools
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
CFG=json.loads((RUN/'plan.json').read_text(encoding='utf-8'))
def clean(x):
 if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
 if isinstance(x,list):return [clean(v) for v in x]
 if isinstance(x,(float,np.floating)) and not np.isfinite(x):return None
 if isinstance(x,np.generic):return x.item()
 return x
def save(df,n):df.to_csv(TAB/n,index=False,encoding='utf-8-sig')
def boolean(s):return s.astype(str).str.lower().isin(['true','1'])
def performance(x):
 t=x.true_label.eq('C2');p=x['predicted.id'].eq('C2');h=p & x['prediction.score.max'].ge(CFG['confidence'])
 return dict(n=len(x),C2_truth=int(t.sum()),C2_pred=int(p.sum()),precision=float((t&p).sum()/p.sum()) if p.any() else None,recall=float((t&p).sum()/t.sum()) if t.any() else None,high_C2=int(h.sum()),high_precision=float((t&h).sum()/h.sum()) if h.any() else None,high_recall=float((t&h).sum()/t.sum()) if t.any() else None)
def identity():
 assert json.loads((RUN/'mapping_done.json').read_text())['pass']
 assert not (RUN/'identity_frozen.json').exists()
 v=pd.read_csv(RUN/'validation_truth.csv').merge(pd.read_csv(RUN/'validation_predictions.csv'),on='cell_key',validate='one_to_one')
 save(v,'T05_reference_holdout_cells.csv.gz')
 metrics=[dict(scope='Conditional_CD8' if CONDITIONAL else 'Full_TNK',**performance(v)),dict(scope='Frozen_CD8',**performance(v[boolean(v.pure_cd8)]))]+[dict(scope=p,**performance(d)) for p,d in v.groupby('patient')]
 save(pd.DataFrame(metrics),'T06_reference_holdout_metrics.csv');pd.crosstab(v.true_label,v['predicted.id']).to_csv(TAB/'T07_reference_holdout_confusion.csv')
 m=pd.read_csv(RUN/'inputs/query_blind_metadata.csv');r=pd.read_csv(RUN/'inputs/observed_RNA_markers.csv.gz')
 p=pd.read_csv(RUN/'query_predictions.csv').merge(m,on='cell_key',validate='one_to_one').merge(r,on='cell_key',validate='one_to_one')
 if CONDITIONAL:
  parent=pd.read_csv(RUN.parent/'query_predictions.csv')[['cell_key','predicted.id','prediction.score.max']].rename(columns={'predicted.id':'parent_TNK_label','prediction.score.max':'parent_TNK_score'})
  p=p.merge(parent,on='cell_key',validate='one_to_one')
  p['parent_nonCD8_warning']=p.parent_TNK_label.str.contains('CD4|Treg|NK|MAIT|mixed') & p.parent_TNK_score.ge(.5)
 sc=[c for c in p if c.startswith('prediction.score.') and c!='prediction.score.max'];s=np.sort(p[sc].to_numpy(),axis=1);p['top2_margin']=s[:,-1]-s[:,-2]
 p['mapped_state']=np.where(p['prediction.score.max']>=CFG['confidence'],p['predicted.id'],'Low_confidence')
 p['old_RNA_rule']=(p.TCF7>0)&p[['IL7R','CCR7','SELL','LEF1']].gt(0).any(axis=1)&(p.GZMB==0)&(p.PRF1==0)
 p['primary_C2']=p.mapped_state.eq('C2')&boolean(p.frozen_CD4neg);p['primary_GZMK']=p.mapped_state.eq('GZMK')&boolean(p.frozen_CD4neg)
 save(p,'T08_cell_RNA_identity_and_old_rule.csv.gz')
 flow=[]
 for pat,d in p.groupby('patient',sort=False):
  c=d.primary_C2;old=d.old_RNA_rule
  flow.append(dict(patient=pat,frozen_CD8=len(d),primary_C2=int(c.sum()),primary_GZMK=int(d.primary_GZMK.sum()),all_winner_C2=int(d['predicted.id'].eq('C2').sum()),low_confidence=int(d.mapped_state.eq('Low_confidence').sum()),old_rule=int(old.sum()),both=int((c&old).sum()),new_only=int((c&~old).sum()),old_only=int((~c&old).sum()),C2_median_score=d.loc[c,'prediction.score.max'].median(),C2_median_margin=d.loc[c,'top2_margin'].median()))
 flow=pd.DataFrame(flow);save(flow,'T09_per_patient_C2_correspondence.csv')
 if CONDITIONAL:save(p.loc[p.primary_C2,['cell_key','patient','parent_TNK_label','parent_TNK_score','parent_nonCD8_warning','CD3D','CD3E','CD8A','CD8B','CD4','TCF7','CCR7','SELL','CD44']],'T09b_C2_parent_lineage_competition.csv')
 if CONDITIONAL:
  a=p[p.primary_C2&~p.old_RNA_rule].copy();b=p[~p.primary_C2&p.old_RNA_rule]
  a['old_fail_TCF7_zero']=a.TCF7.eq(0);a['old_fail_other_early_zero']=a[['IL7R','CCR7','SELL','LEF1']].eq(0).all(axis=1);a['old_fail_GZMB_nonzero']=a.GZMB.gt(0);a['old_fail_PRF1_nonzero']=a.PRF1.gt(0)
  reasons=['old_fail_TCF7_zero','old_fail_other_early_zero','old_fail_GZMB_nonzero','old_fail_PRF1_nonzero']
  a['reason_combination']=a.apply(lambda r:';'.join(c for c in reasons if r[c]),axis=1)
  save(a,'T22_new_only_old_rule_failure_details.csv.gz');save(b.groupby(['patient','mapped_state']).size().rename('cells').reset_index(),'T23_old_only_new_mapping_destinations.csv')
 save(p.groupby(['patient','mapped_state'],sort=False).size().rename('n').reset_index(),'T10_competing_RNA_assignments.csv')
 rows=[];genes=[c for c in r if c!='cell_key']
 for (pat,st),d in p.groupby(['patient','mapped_state']):
  for g in genes:rows.append(dict(patient=pat,state=st,gene=g,n_cells=len(d),detected=int((d[g]>0).sum()),pct_detected=100*(d[g]>0).mean(),mean_logRNA=np.log1p(d[g]*10000/d.RNA_UMI_original).mean()))
 marker=pd.DataFrame(rows);save(marker,'T11_patient_state_marker_evidence.csv')
 dif=[]
 for (pat,g),d in marker.groupby(['patient','gene']):
  z=d.set_index('state')
  if {'C2','GZMK'}<=set(z.index):dif.append(dict(patient=pat,gene=g,n_C2=z.loc['C2','n_cells'],n_GZMK=z.loc['GZMK','n_cells'],delta_logRNA=z.loc['C2','mean_logRNA']-z.loc['GZMK','mean_logRNA'],delta_pct=z.loc['C2','pct_detected']-z.loc['GZMK','pct_detected']))
 save(pd.DataFrame(dif),'T12_patient_marker_C2_minus_GZMK.csv')
 q=p.assign(UMI=p.RNA_UMI_original).groupby(['patient','mapped_state']).agg(n=('cell_key','size'),UMI_median=('UMI','median'),score_median=('prediction.score.max','median'),margin_median=('top2_margin','median')).reset_index();save(q,'T13_depth_and_assignment_evidence.csv')
 out=dict(pass_=True,CD127_read_for_identity=False,symptom_labels_read=False,identity_sha256=sha(TAB/'T08_cell_RNA_identity_and_old_rule.csv.gz'),per_patient=flow.to_dict('records'),validation=metrics,statement='Reference-mapped C2 correspondence, marker consistency and sample support; not independent stemness/function proof.')
 dump(RUN/'identity_frozen.json',clean(out));print(json.dumps(clean(out),ensure_ascii=False,indent=2))
def patient_stats(vals):
 x=np.asarray(vals,float);x=x[np.isfinite(x)];n=len(x)
 if n<2:return dict(n=n,mean_delta=float(np.mean(x)) if n else None,status='DESCRIPTIVE_ONLY')
 tt=stats.ttest_1samp(x,0);ci=tt.confidence_interval()
 signs=np.array(list(itertools.product([-1,1],repeat=n)));null=(signs*x).mean(axis=1);p=np.mean(np.abs(null)>=abs(x.mean())-1e-12)
 return dict(n=n,mean_delta=x.mean(),median_delta=np.median(x),ci_low=ci.low,ci_high=ci.high,p_paired_t=tt.pvalue,p_exact_signflip=p,signflip_assignments=2**n,positive_patients=int((x>0).sum()),negative_patients=int((x<0).sum()),status='PATIENT_LEVEL')
def protein():
 ident=json.loads((RUN/'identity_frozen.json').read_text());assert not ident['CD127_read_for_identity']
 assert sha(TAB/'T08_cell_RNA_identity_and_old_rule.csv.gz')==ident['identity_sha256']
 assert not (RUN/'protein_done.json').exists()
 p=pd.read_csv(TAB/'T08_cell_RNA_identity_and_old_rule.csv.gz').merge(pd.read_csv(RUN/'inputs/protein_locked.csv.gz'),on=['cell_key','patient'],validate='one_to_one')
 save(p,'T14_cell_identity_and_measured_protein.csv.gz')
 variants={'primary_score50_min5':('mapped_state',5),'all_winner_min5':('predicted.id',5),'primary_score50_min8':('mapped_state',8)}
 rows=[];summ=[];state_means=[];technical=[]
 for arm,(col,mn) in variants.items():
  for pat,d in p[boolean(p.frozen_CD4neg)].groupby('patient'):
   a=d[d[col]=='C2'];b=d[d[col]=='GZMK'];na=len(a);nb=len(b);eligible=min(na,nb)>=mn
   x=dict(arm=arm,patient=pat,n_C2=na,n_GZMK=nb,eligible=eligible,C2_CD127=a.ADT_CD127.mean(),GZMK_CD127=b.ADT_CD127.mean(),delta=a.ADT_CD127.mean()-b.ADT_CD127.mean(),C2_CD127_median=a.ADT_CD127.median(),GZMK_CD127_median=b.ADT_CD127.median(),status='ELIGIBLE' if eligible else 'SMALL_OR_MISSING_GROUP_DESCRIPTIVE')
   rows.append(x)
  dd=pd.DataFrame(rows);dd=dd[(dd.arm==arm)&dd.eligible];summ.append(dict(arm=arm,**patient_stats(dd.delta)))
 patient=pd.DataFrame(rows);save(patient,'T15_per_patient_CD127_comparison.csv');save(pd.DataFrame(summ),'T16_CD127_patient_level_tests.csv')
 d=patient[(patient.arm=='primary_score50_min5')&patient.eligible];loo=[]
 for pat in d.patient:loo.append(dict(left_out=pat,**patient_stats(d.loc[d.patient!=pat,'delta'])))
 save(pd.DataFrame(loo),'T17_leave_one_patient_CD127.csv')
 # Supplementary measured-protein comparisons: same frozen identity, no marker search for minimum P.
 supp=[]
 for g in ['CD3','CD8','CD4','CCR7','CD62L','CD45RA','CD45RO','CD69','CD95','PD1']:
  ds=[]
  for pat,x in p.groupby('patient'):
   a=x[x.primary_C2];b=x[x.primary_GZMK]
   if min(len(a),len(b))>=5:ds.append(a['ADT_'+g].mean()-b['ADT_'+g].mean())
  supp.append(dict(marker=g,**patient_stats(ds)))
 supp=pd.DataFrame(supp);ok=supp.p_paired_t.notna();supp.loc[ok,'FDR_BH']=multipletests(supp.loc[ok,'p_paired_t'],method='fdr_bh')[1];save(supp,'T18_supplementary_protein_family.csv')
 for (pat,st),x in p.groupby(['patient','mapped_state']):
  for g in ['CD127','CD3','CD8','CD4','CCR7','CD62L','CD45RA','CD45RO','CD69','CD95','PD1']:state_means.append(dict(patient=pat,state=st,marker=g,n=len(x),mean_CLR=x['ADT_'+g].mean(),median_CLR=x['ADT_'+g].median()))
 save(pd.DataFrame(state_means),'T19_patient_state_protein_evidence.csv')
 for pat,x in p.groupby('patient'):
  a=x[x.primary_C2];b=x[x.primary_GZMK]
  technical.append(dict(patient=pat,n_C2=len(a),n_GZMK=len(b),CD127_raw_mean_C2=a.raw_ADT_CD127.mean(),CD127_raw_mean_GZMK=b.raw_ADT_CD127.mean(),CD127_background_delta=a.CD127_frozen_background.mean()-b.CD127_frozen_background.mean(),background_C2_finite=a.CD127_frozen_background.notna().sum(),background_GZMK_finite=b.CD127_frozen_background.notna().sum()))
 save(pd.DataFrame(technical),'T20_frozen_background_and_raw_context.csv')
 old=p[p.old_RNA_rule];con=dict(old_rule_total=int(p.old_RNA_rule.sum()),new_primary_total=int(p.primary_C2.sum()),both=int((p.primary_C2&p.old_RNA_rule).sum()))
 result=dict(pass_=True,identity_sha256_unchanged=sha(TAB/'T08_cell_RNA_identity_and_old_rule.csv.gz')==ident['identity_sha256'],primary=summ[0],sensitivity=summ[1:],LOO=loo,old_new=con,clinical_symptom_test=False,CD127_reestimated_from_actual_ADT=True)
 dump(RUN/'protein_done.json',clean(result));print(json.dumps(clean(result),ensure_ascii=False,indent=2))
if sys.argv[1]=='identity':identity()
elif sys.argv[1]=='protein':protein()
else:raise ValueError(sys.argv[1])
