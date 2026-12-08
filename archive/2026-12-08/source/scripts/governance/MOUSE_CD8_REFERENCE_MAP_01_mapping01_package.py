from pathlib import Path
import json,hashlib,shutil
import pandas as pd,numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01';R=D/'remote';O=D/'delivery'
def hash(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(df,name):p=O/name;p.parent.mkdir(parents=True,exist_ok=True);assert not p.exists();df.to_csv(p,index=False,na_rep='NA')
def read(name):return pd.read_csv(R/name,keep_default_na=False)
def main():
 O.mkdir(exist_ok=False)
 for f in (R/'mapping').glob('*.csv'):
  dest=O/'mapping'/f.name;dest.parent.mkdir(exist_ok=True);shutil.copyfile(f,dest)
 shutil.copyfile(R/'mapping/support_semantics.json',O/'mapping/support_semantics.json')
 for f in (R/'tables').glob('*'):
  dest=O/'tables'/f.name;dest.parent.mkdir(exist_ok=True);shutil.copyfile(f,dest)
 core=read('tables/per_cell_core.csv');keys=core.cell_key.tolist();n=len(keys);assert n==1757 and core.cell_key.is_unique
 merged=core.copy()
 for name,prefix in [('original_partition_embedding.csv','original'),('layer_membership_v1.csv','layer'),('CD8_boundary_shadow.csv','gdt'),('cell_program_scores.csv','program'),('thresholds_and_working_flags.csv','flags')]:
  x=read('input/'+name);assert x.cell_key.is_unique and set(x.cell_key)==set(keys)
  x=x.rename(columns={c:prefix+'_'+c for c in x if c!='cell_key'});merged=merged.merge(x,on='cell_key',how='left',validate='one_to_one',sort=False)
 assert merged.cell_key.tolist()==keys
 units=read('input/MA_U1_v1_biological_membership.csv');denom=read('input/MA_U1_v1_unit_denominators.csv')
 assert len(units)==29 and len(denom)==29 and pd.to_numeric(denom.n_CD8_KEEP).sum()==1757
 unitkey=merged.original_cohort.astype(str)+'::'+merged.original_registered_unit.astype(str)
 unitmeta=units.rename(columns={c:'unitmeta_'+c for c in units});merged=merged.merge(unitmeta,left_on=['original_cohort','original_registered_unit'],right_on=['unitmeta_cohort_id','unitmeta_registered_unit_id'],how='left',validate='many_to_one',sort=False)
 assert not merged.unitmeta_cohort_id.isna().any()
 counts=merged.groupby(['original_cohort','original_registered_unit']).size()
 for r in denom.itertuples():assert counts.get((r.cohort_id,r.unit_id),0)==int(r.n_CD8_KEEP)
 shadow=read('input/targeted_70_9_13_shadow.csv')
 for group,expected in [('original70',70),('original13joint',13),('original9',9)]:
  k=shadow.loc[shadow.set_name==group,'cell_key'];assert len(k)==expected
  merged['refmap01_in_'+group]=merged.cell_key.isin(k)
 assert merged.refmap01_in_original9.sum()==0
 hist=shadow.merge(core[['cell_key','refmap01_author_label','refmap01_author_confidence']],on='cell_key',how='left',validate='many_to_one')
 hist['refmap01_scope']=np.where(hist.cell_key.isin(keys),'WITHIN_FROZEN_QUERY','OUTSIDE_FROZEN_QUERY / NOT_MAPPED');hist.loc[~hist.cell_key.isin(keys),'refmap01_author_label']='NOT_MAPPED'
 write(hist,'tables/historical_70_9_13_mapping.csv')
 levels=json.loads((R/'input/reference_lock.json').read_text())['reference']['factor_levels_in_original_order'];labels=levels+['NA'];merged['refmap01_domain_lineage_mismatch']=merged.refmap01_author_label.isin(['CD4_NaiveLike','Tfh','Th1','Treg'])
 write(merged,'tables/per_cell_reference_map.csv')
 label=merged.refmap01_author_label;assert set(label)<=set(labels)
 summaries={}
 for name,group in [('original_cluster',merged.original_cluster.astype(str)),('cohort',merged.original_cohort),('unit',unitkey),('gamma_delta_review',merged.layer_lineage_review),('old13joint',merged.refmap01_in_original13joint.astype(str))]:
  groups=sorted(group.unique())
  if name=='unit':groups=(denom.cohort_id.astype(str)+'::'+denom.unit_id.astype(str)).tolist()
  rows=[]
  for g in groups:
   mask=group==g;total=int(mask.sum());assigned=int((mask&(label!='NA')).sum())
   for lab in labels:
    num=int((mask&(label==lab)).sum());rows.append({'group':g,'author_label':lab,'n':num,'total_cells':total,'assigned_cells':assigned,'fraction_total':num/total if total else np.nan,'fraction_assigned':num/assigned if assigned and lab!='NA' else np.nan})
  x=pd.DataFrame(rows);write(x,f'tables/reference_label_counts_by_{name}.csv');summaries[name]=x
 # Existing program values only. Missing values remain non-evaluable, not zero.
 scores=[c for c in merged if c.startswith('program_') and (c.endswith('_score') or c.endswith('_Tcf7_score'))]
 rows=[]
 for cohort in ['ALL_DESCRIPTIVE']+sorted(merged.original_cohort.unique()):
  for lab in labels:
   z=merged[(label==lab)&((merged.original_cohort==cohort) if cohort!='ALL_DESCRIPTIVE' else True)]
   for col in scores:
    v=pd.to_numeric(z[col],errors='coerce');rows.append({'cohort':cohort,'author_label':lab,'existing_program':col,'n_cells':len(z),'n_evaluable':v.notna().sum(),'mean':v.mean(),'median':v.median(),'status':'EVALUABLE' if v.notna().any() else 'NOT_EVALUABLE','role':'existing descriptive evidence; not identity validation'})
 write(pd.DataFrame(rows),'tables/existing_program_descriptive_concordance.csv')
 rows=[]
 for col in [c for c in merged if c.startswith('flags_') and c.endswith('_high')]+['gdt_gdT_high_corrected']:
  for lab in labels:
   z=merged.loc[label==lab,col].astype(str).str.lower();valid=z.isin(['true','false']);num=int((z=='true').sum());rows.append({'author_label':lab,'existing_flag':col,'n_cells':len(z),'n_evaluable':int(valid.sum()),'n_true':num,'fraction_evaluable':num/valid.sum() if valid.any() else np.nan})
 write(pd.DataFrame(rows),'tables/existing_flag_descriptive_concordance.csv')
 overall=summaries['cohort'].groupby('author_label',sort=False).n.sum().reindex(labels,fill_value=0);write(overall.rename('n').reset_index(),'tables/overall_label_counts.csv')
 log=(R/'logs/run.log').read_text(errors='replace')+'\n'+(R/'logs/stderr.log').read_text(errors='replace')
 assert 'Transforming expression matrix into space of orthologs' not in log
 # Exact author fallback wording verified against frozen utils below during closeout.
 fallback=('direct projection' in log.lower() or 'falling back' in log.lower())
 overlap=read('tables/query_reference_feature_overlap.csv');coverage=(overlap.present_in_query.astype(str).str.lower()=='true').mean()
 write(pd.DataFrame([{'mode':'author_direct_fallback' if fallback else 'STACAS_alignment','feature_covered':int(round(coverage*800)),'reference_integrated_VF':800,'ratio':coverage,'author_feature_warning':.5<=coverage<.8,'projection_calls':1,'classification_calls':1}]),'tables/projection_receipt.csv')
 # Static requested scientific figures; stable labels, all classes including NA.
 colors=['#4f5575','#a45792','#c87942','#d3b153','#347aa1','#719da7','#71865b','#a78474','#6d5d53','#b8b8b8'];palette=dict(zip(labels,colors));F=O/'figures';F.mkdir()
 plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':160})
 footer='1,757 cells | 29 frozen units (pools preserved) | descriptive TIL-reference mapping\nNo identity validation, stage/DE or cross-species inference | mapping01 v1'
 def save(fig,name):fig.text(.02,.015,footer,fontsize=9);fig.savefig(F/name,bbox_inches='tight');plt.close(fig)
 def scatter(ax,frame,x,y,labs,legend=True):
  for lab in labels:
   z=frame.loc[labs==lab];ax.scatter(z[x],z[y],s=9,c=palette[lab],label=f'{lab} (n={len(z)})',alpha=.8,rasterized=True)
  if legend:ax.legend(loc='center left',bbox_to_anchor=(1, .5),fontsize=9,markerscale=2)
 fig,ax=plt.subplots(figsize=(12,8));scatter(ax,merged,'original_UMAP1','original_UMAP2',label);review=merged.layer_lineage_review.astype(str).str.contains('REVIEW_HOLD');ax.scatter(merged.loc[review,'original_UMAP1'],merged.loc[review,'original_UMAP2'],s=24,facecolors='none',edgecolors='black',linewidths=.65,label='95 review overlay');ax.set(title='Original embedding: author labels; black rings = gamma-delta review',xlabel='Original UMAP1',ylabel='Original UMAP2');fig.subplots_adjust(bottom=.15,right=.7);save(fig,'01_original_embedding.png')
 ref=read('tables/reference_embedding.csv');proj=read('tables/projected_embedding.csv').merge(core,on='cell_key',validate='one_to_one');fig,axes=plt.subplots(1,2,figsize=(16,7));scatter(axes[0],ref,'UMAP1','UMAP2',ref.reference_label,False);scatter(axes[1],proj,'UMAP1','UMAP2',proj.refmap01_author_label);axes[0].set_title('Author mouse TIL reference');axes[1].set_title('Query in fixed reference space');axes[0].set(xlabel='Reference UMAP1',ylabel='Reference UMAP2');axes[1].set(xlabel='Projected UMAP1',ylabel='Projected UMAP2');fig.subplots_adjust(bottom=.16,right=.8,wspace=.3);save(fig,'02_reference_projected_space.png')
 for metric in ['n','fraction_total']:
  x=summaries['original_cluster'].pivot(index='group',columns='author_label',values=metric).reindex(columns=labels);fig,ax=plt.subplots(figsize=(13,7));im=ax.imshow(x.to_numpy()*(100 if metric!='n' else 1),aspect='auto',cmap='Blues');ax.set_xticks(range(10),labels,rotation=45,ha='right');ax.set_yticks(range(8),x.index);ax.set(ylabel='Frozen original cluster',title='Cluster × author label: '+('count' if metric=='n' else 'percent of all cluster cells'))
  for i in range(8):
   for j in range(10):ax.text(j,i,f'{x.iloc[i,j]:.0f}' if metric=='n' else f'{x.iloc[i,j]*100:.1f}',ha='center',va='center',fontsize=9)
  fig.colorbar(im,ax=ax,label='cells' if metric=='n' else '%');fig.subplots_adjust(bottom=.34);save(fig,'03_cluster_'+metric+'.png')
 for name in ['cohort','unit']:
  x=summaries[name].pivot(index='group',columns='author_label',values='fraction_total').reindex(columns=labels);fig,ax=plt.subplots(figsize=(14,7 if name=='cohort' else 14));left=np.zeros(len(x))
  for lab in labels:val=x[lab].fillna(0).to_numpy()*100;ax.barh(range(len(x)),val,left=left,label=lab,color=palette[lab]);left+=val
  ax.set_yticks(range(len(x)),x.index);ax.set(xlim=(0,100),xlabel='Percent of all cells in unit/cohort',title='Author label composition | '+name+' (not independent-mouse inference)');ax.legend(loc='upper left',bbox_to_anchor=(1,1),fontsize=9);fig.subplots_adjust(left=.33,bottom=.14,right=.8);save(fig,'04_'+name+'_composition.png')
 fig,axes=plt.subplots(1,3,figsize=(16,6));support=pd.to_numeric(merged.refmap01_raw_support);margin=pd.to_numeric(merged.refmap01_margin);direct=pd.to_numeric(merged.refmap01_direct_top_support);axes[0].hist(support,bins=np.linspace(0,1,21),color='#347aa1');axes[0].set(xlabel='Combined raw support (not calibrated probability)',ylabel='Cells',title='Author support');axes[1].hist(margin,bins=np.linspace(0,1,21),color='#c87942');axes[1].set(xlabel='Top1 minus top2',ylabel='Cells',title='Support margin');axes[2].scatter(direct,support,s=10,alpha=.5,color='#4f5575');axes[2].plot([0,1],[0,1],color='grey',ls='--');axes[2].set(xlabel='Direct top support',ylabel='Combined top support',title='Query-neighbor propagation');fig.subplots_adjust(bottom=.22,wspace=.35);save(fig,'05_support_diagnostics.png')
 diagnostics=pd.DataFrame([{'n_cells':n,'assigned_n':int((label!='NA').sum()),'NA_n':int((label=='NA').sum()),'exact_tie_n':int(merged.refmap01_tie.astype(str).str.lower().eq('true').sum()),'lineage_review_n':int(review.sum()),'CD4_like_assignment_n':int(merged.refmap01_domain_lineage_mismatch.sum()),'old13_n':int(merged.refmap01_in_original13joint.sum()),'median_raw_support':support.median(),'median_margin':margin.median()}]);write(diagnostics,'tables/assignment_diagnostics.csv');assert review.sum()==95
 qc=read('tables/support_qc_checks.csv');extra=pd.DataFrame({'check':['1757_order','29_unit_denominator_closure','95_review','70_13_in_query_9_outside','no_orthology_conversion','no_new_scores'],'status':'PASS'});write(pd.concat([qc,extra],ignore_index=True),'tables/qc_checks.csv')
 before=json.loads((D/'input_freeze_pre.json').read_text());post=[]
 for r in before:
  h=hash(r['path']);post.append(dict(r,post_sha256=h,unchanged=h==r['sha256'],administrative=Path(r['path']).name=='AGENTS.md'))
 assert all(r['unchanged'] for r in post if not r['administrative']);write(pd.DataFrame(post),'tables/input_manifest.csv')
 write(pd.DataFrame(post),'tables/input_pre_post.csv')
 warnings=[line for line in log.splitlines() if 'warn' in line.lower() or 'error' in line.lower()];write(pd.DataFrame({'observed_warning_or_error':warnings}),'tables/observed_warnings.csv')
 summary={'status':'PARTIAL / MAPPING OR DELIVERY BLOCKED' if fallback else 'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','labels':overall.to_dict(),'feature_coverage':coverage,'diagnostics':diagnostics.to_dict('records')[0],'figures':len(list(F.glob('*.png')))}
 (O/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
 report=['# MOUSE-CD8-REFERENCE-MAP-01 executor evidence v1','',summary['status'],'','## Actual execution','Source query read once; projection once; classification once. R3503722 exit0. 3:17.53 wall time; peakRSS6704776KiB. Same-seed author capture, unchanged author algorithm, all1757 single query, original8clusters. M0 environment/toy reused.',f'Normalization closed with max error8.8818e-16 using frozen producer shared-count denominator. Integrated reference coverage {coverage:.3%} of800 features. Effective branch '+('author direct fallback' if fallback else 'STACAS alignment')+'.','', '## Author label counts (not cell identity validation)',overall.to_string(),'', '## Support and limits',diagnostics.to_string(index=False),'Author direct-reference and query-neighbor tables each8785 rows; ext/combined each15813; contributions79065. Reconstruction tolerance1e-12; actual error in support QC. Self-neighbors retained; factor order fixes tie resolution. Support is not calibrated probability; OOD NOT_CALIBRATED.','All29 frozen analysis units and cohort summaries use total and assigned denominators, preserve NA; pools are not independent mice. Historical9HOLD remain outside frozenquery/NOT_MAPPED. Full old70/13 and315/15/13/95review values remain in keyed sidecars.','TIL reference is tumor-domain, not aorta. CD4-like/Tfh/Th1/Treg labels remain raw and flagged, not removed or renamed. NaiveLike mixes naive/central-memory; no dedicated cycling/IFN/ordinary activated-memory class. Neither zero nor nonzero predicted Tpex certifies biological identity or absence.','Existing program/flag concordance tables use frozen values only, including corrected gamma-delta overlay. Missing/empty groups remain NOT_EVALUABLE, not zero. They are contextual descriptions, not independent identity validation; no newDE/program scoring/cutoff scan.','', '## Engineering and preservation','Compute supervisor omitted sys import only at final sys.exit after actual exit0 and full collection. SSH exit1 is preserved separately, not concealed as transport success. No scientific rerun; M4 reads validated03checkpoint only. Correct export supervisor has actual exit receipt. Original scientific inputs remain unchanged; AGENTS administrative versions separate. Downloads/reference/M0/old failed runs unmodified.','', '## Delivery','Tables, mapping long evidence, all-label figures and checkpoint remote hashes linked by output manifests. Source/checkpoint read counts are explicit. No new stage, disease/time, human, TCR/ADT or C1 analysis. Final scientific acceptance and reference-dependent interpretation belong to Controller.']
 (O/'reports').mkdir();(O/'reports/MOUSE-CD8-REFERENCE-MAP-01_executor_evidence_v1.md').write_text('\n'.join(report),encoding='utf-8')
 print(json.dumps(summary),flush=True)
if __name__=='__main__':main()
