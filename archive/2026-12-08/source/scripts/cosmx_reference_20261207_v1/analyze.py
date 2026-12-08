from pathlib import Path
import sys,json,hashlib
import numpy as np,pandas as pd
from scipy.stats import fisher_exact,mannwhitneyu,spearmanr
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/COSMX_REFERENCE_20261207_v1/run01';TAB=ROOT/'results/tables/COSMX_REFERENCE_20261207_v1';FIG=ROOT/'results/figures/COSMX_REFERENCE_20261207_v1'
PREFIX='conditional_' if '--conditional' in sys.argv else ('depthmatch_' if '--depthmatch' in sys.argv else '')
if PREFIX:
 sub='conditional_CD8' if PREFIX=='conditional_' else 'depth_matched'
 TAB=TAB/sub;FIG=FIG/sub;TAB.mkdir(exist_ok=True);FIG.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def savefig(f,name):
 for ext in ['png','svg','pdf']:f.savefig(FIG/f'{name}.{ext}',dpi=300,bbox_inches='tight')
 plt.close(f)
def metrics(d):
 true=d.true_label.eq('C2');pred=d['predicted.id'].eq('C2');hi=pred&d['prediction.score.max'].ge(.5)
 return {'n':len(d),'true_C2':int(true.sum()),'pred_C2':int(pred.sum()),'C2_precision':float((true&pred).sum()/pred.sum()) if pred.any() else None,'C2_recall':float((true&pred).sum()/true.sum()) if true.any() else None,'high_C2':int(hi.sum()),'high_C2_precision':float((true&hi).sum()/hi.sum()) if hi.any() else None,'high_C2_recall':float((true&hi).sum()/true.sum()) if true.any() else None}
if sys.argv[1]=='identity':
 assert json.loads((RUN/(PREFIX+'done.json' if PREFIX else 'mapping_done.json')).read_text())['pass'] and not (RUN/f'{PREFIX}identity_evidence_frozen.json').exists()
 v=pd.read_csv(RUN/'validation_truth.csv').merge(pd.read_csv(RUN/f'{PREFIX}validation_predictions.csv'),on='barcode',validate='one_to_one');v.to_csv(TAB/'T03_heldout_validation_cells.csv',index=False)
 if PREFIX=='conditional_':
  rm=pd.read_csv(RUN/'inputs/reference_labels.csv');v['in_frozen_CD8']=v.barcode.isin(rm.loc[rm.pure_cd8,'barcode']);v.to_csv(TAB/'T03_allT_heldout_predictions_for_lineage_diagnostic.csv',index=False);v=v[v.in_frozen_CD8].copy();v.to_csv(TAB/'T03_heldout_validation_cells.csv',index=False)
 rows=[dict(sample_batch='ALL',**metrics(v))]+[dict(sample_batch=n,**metrics(d)) for n,d in v.groupby('sample_batch')];pd.DataFrame(rows).to_csv(TAB/'T04_heldout_validation_metrics.csv',index=False)
 pd.crosstab(v.true_label,v['predicted.id']).to_csv(TAB/'T05_heldout_confusion_matrix.csv')
 p=pd.read_csv(RUN/f'{PREFIX}spatial_predictions.csv').rename(columns={'barcode':'cell_key'}).merge(pd.read_csv(RUN/'inputs/query_blind_metadata.csv'),on='cell_key',validate='one_to_one')
 if PREFIX=='conditional_':
  par=pd.read_csv(RUN/'depthmatch_spatial_predictions.csv')[['barcode','predicted.id','prediction.score.max']].rename(columns={'barcode':'cell_key','predicted.id':'parent_predicted_label','prediction.score.max':'parent_score'})
  p=p.merge(par,on='cell_key',validate='one_to_one');p['parent_nonCD8_warning']=p.parent_predicted_label.str.contains('CD4|Treg|NK|MAIT|Innate|mixed')&p.parent_score.ge(.5)
 scorecols=[c for c in p if c.startswith('prediction.score.') and c!='prediction.score.max'];scores=np.sort(p[scorecols].values,axis=1);p['top2_margin']=scores[:,-1]-scores[:,-2];p['C2_predicted']=p['predicted.id'].eq('C2');p['C2_score50']=p.C2_predicted&p['prediction.score.max'].ge(.5)
 raw=pd.read_csv(RUN/'inputs/query_counts.csv.gz').set_index('cell_key');core=['TCF7','CCR7','SELL','CD44'];eff=['GZMB','PRF1','GNLY'];stroma=['ACTA2','COL1A1','TAGLN','DCN','LUM'];panel=core+['IL7R','GZMK','NKG7','CD3D','CD3E','CD8A','CD8B','CD4']+eff+stroma
 for g in panel:
  if g in raw:p['RNA_'+g]=p.cell_key.map(raw[g])
 p['core_detected_count']=p[['RNA_'+g for g in core]].gt(0).sum(axis=1);p['cytotoxic_detected_count']=p[['RNA_'+g for g in eff]].gt(0).sum(axis=1);p['stromal_detected_count']=p[['RNA_'+g for g in stroma if 'RNA_'+g in p]].gt(0).sum(axis=1)
 p.to_csv(TAB/'T06_spatial_predictions_blind.csv.gz',index=False)
 strict=p[p.is_Strict_CD8.eq(1)].copy();rows=[]
 for n,d in strict.groupby('sample'):
  rows.append({'sample':n,'Strict_CD8':len(d),'C2_predicted':int(d.C2_predicted.sum()),'C2_score50':int(d.C2_score50.sum()),'C2_score_median':float(d['prediction.score.C2'].median()),'C2_pred_median_maxscore':float(d.loc[d.C2_predicted,'prediction.score.max'].median()) if d.C2_predicted.any() else None,'CD4_label_predicted':int(d['predicted.id'].str.contains('CD4|Treg').sum()),'reference_naive_mixed_predicted':int(d['predicted.id'].eq('Naive_Tcm_mixed').sum())})
 ledger=pd.DataFrame(rows);ledger.to_csv(TAB/'T07_strict_CD8_mapping_by_donor.csv',index=False)
 strict.groupby(['sample','predicted.id']).size().rename('cells').reset_index().to_csv(TAB/'T08_competing_labels_in_strict_CD8.csv',index=False)
 mr=[]
 for (sample,lab),d in strict.assign(group=np.where(strict.C2_predicted,'Predicted_C2','Other_predicted')).groupby(['sample','group']):
  for g in panel:
   if 'RNA_'+g in d:mr.append({'sample':sample,'group':lab,'gene':g,'n':len(d),'detected':int(d['RNA_'+g].gt(0).sum()),'pct_detected':100*d['RNA_'+g].gt(0).mean(),'mean_counts':d['RNA_'+g].mean()})
 markers=pd.DataFrame(mr);markers.to_csv(TAB/'T09_measured_marker_consistency.csv',index=False)
 qs=[]
 for sample,d in strict.groupby('sample'):
  for lab,x in d.groupby('C2_predicted'):
   qs.append({'sample':sample,'C2_predicted':bool(lab),'n':len(x),'median_shared_UMI':float(x.shared_panel_UMI.median()),'median_core_genes':float(x.core_detected_count.median()),'median_cytotoxic_genes':float(x.cytotoxic_detected_count.median()),'stromal_any_fraction':float(x.stromal_detected_count.gt(0).mean()),'ultraclean_fraction':float(x.is_UltraClean_CD8.mean()),'median_score':float(x['prediction.score.max'].median()),'median_margin':float(x.top2_margin.median())})
 pd.DataFrame(qs).to_csv(TAB/'T10_mapping_depth_and_contamination.csv',index=False)
 summary={'mapping_complete':True,'arm':PREFIX or 'full_depth_TNK','regional_labels_read':False,'reference_count_crosscheck':json.loads((RUN/'reference_count_crosscheck.json').read_text()),'heldout_validation':metrics(v),'per_donor':ledger.replace({np.nan:None}).to_dict('records'),'terminology':'Reference-predicted C2-like CD8; assignment is not new formal annotation or stem-cell functional validation','validation_note':'Seven donors held out of anchor reference; shared panel counts binomial-thinned to expected 125 UMI. Conditional arm metrics are within independently frozen pure-CD8 only. Not an independent spatial ground truth. Marker expression is consistency, not independent validation.', 'identity_output_sha256':hashlib.sha256((TAB/'T06_spatial_predictions_blind.csv.gz').read_bytes()).hexdigest()}
 dump(RUN/f'{PREFIX}identity_evidence_frozen.json',summary);print(json.dumps(summary,ensure_ascii=False,indent=2))
 f,ax=plt.subplots(1,3,figsize=(14,4.3));tp=v.true_label.eq('C2');vp=v['predicted.id'].eq('C2');cm=np.array([[(tp&vp).sum(),(tp&~vp).sum()],[(~tp&vp).sum(),(~tp&~vp).sum()]])
 ax[0].imshow(cm,cmap='Blues');ax[0].set(xticks=[0,1],xticklabels=['Pred C2','Other'],yticks=[0,1],yticklabels=['True C2','Other'],title='A  Held-out donors; panel + depth matched')
 for i in range(2):
  for j in range(2):ax[0].text(j,i,str(cm[i,j]),ha='center',va='center',color='white' if cm[i,j]>cm.max()/2 else 'black')
 d=markers[markers['sample'].eq('Severe_S496626')];genes=core+['IL7R','GZMK']+eff
 for offset,(lab,color) in enumerate([('Predicted_C2','#1b3b6f'),('Other_predicted','#bac7d8')]):
  yy=d[d.group.eq(lab)].set_index('gene').reindex(genes).pct_detected;ax[1].bar(np.arange(len(genes))+offset*.37,yy,.37,label=lab,color=color)
 ax[1].set(xticks=np.arange(len(genes))+.185,xticklabels=genes,ylabel='Measured RNA detection (%)',title='B  Severe donor: marker consistency');ax[1].tick_params(axis='x',rotation=65);ax[1].legend(fontsize=8)
 for lab,color in [(False,'#9ca3af'),(True,'#1b3b6f')]:
  d=strict[strict.C2_predicted.eq(lab)];ax[2].scatter(d.shared_panel_UMI,d['prediction.score.C2'],s=13,c=color,alpha=.7,label='Pred C2' if lab else 'Other')
 ax[2].set(xscale='log',xlabel='Shared-panel UMI',ylabel='C2 transfer score',title='C  Strict CD8; all 3 donors');ax[2].legend(fontsize=8);f.tight_layout();savefig(f,'Fig01_reference_mapping_identity')
elif sys.argv[1]=='regions':
 identity=json.loads((RUN/f'{PREFIX}identity_evidence_frozen.json').read_text());assert identity['regional_labels_read']==False
 p=pd.read_csv(TAB/'T06_spatial_predictions_blind.csv.gz');z=pd.read_csv(ROOT/'results/COSMX_C2_LUO_20261205_v1/run01/inputs/Severe_QC_allsections_frozen_zones.csv.gz')
 print('REGION COLUMNS',z.columns.tolist())
 if not (RUN/'region_schema.json').exists():dump(RUN/'region_schema.json',{'columns':z.columns.tolist(),'types':z.dtypes.astype(str).to_dict()})
 assert hashlib.sha256((TAB/'T06_spatial_predictions_blind.csv.gz').read_bytes()).hexdigest()==identity['identity_output_sha256']
 keep=['cell_key','section_id','blind_zone','x_mm','y_mm','fov','is_Early_Any4_NonCyto','is_Bcell_ref']
 s=p[p['sample'].eq('Severe_S496626')&p.is_Strict_CD8.eq(1)].merge(z[keep],on='cell_key',validate='one_to_one');assert len(s)==369
 s.to_csv(TAB/'T11_severe_strict_CD8_region_predictions.csv',index=False)
 groups=['1_Adv_ELS_Aggregate','3_Adv_NonAggregate','5_Plaque_Intima'];rows=[]
 for scope,d in [('All_sections',s),('Section3',s[s.section_id.eq(3)])]:
  for zone,x in d.groupby('blind_zone'):
   rows.append({'scope':scope,'zone':zone,'CD8_n':len(x),'predicted_C2_n':int(x.C2_predicted.sum()),'score50_C2_n':int(x.C2_score50.sum()),'old_EarlyAny4_n':int(x.is_Early_Any4_NonCyto.sum()),'predicted_C2_pct':100*x.C2_predicted.mean(),'score50_C2_pct':100*x.C2_score50.mean(),'old_EarlyAny4_pct':100*x.is_Early_Any4_NonCyto.mean(),'median_C2_transfer_score':x['prediction.score.C2'].median()})
 ledger=pd.DataFrame(rows);ledger.to_csv(TAB/'T12_frozen_region_candidate_counts.csv',index=False)
 tests=[];main=s[s.section_id.eq(3)]
 for target in groups[1:]:
  a=main[main.blind_zone.eq(groups[0])];b=main[main.blind_zone.eq(target)]
  for endpoint in ['C2_predicted','C2_score50','is_Early_Any4_NonCyto']:
   na=int(a[endpoint].sum());nb=int(b[endpoint].sum());odds,pvalue=fisher_exact([[na,len(a)-na],[nb,len(b)-nb]])
   tests.append({'contrast':groups[0]+' vs '+target,'endpoint':endpoint,'n1':len(a),'positive1':na,'n2':len(b),'positive2':nb,'p_Fisher_cell_descriptive':pvalue,'independent_donors':1,'interpretation':'within-donor descriptive; candidate identity conditional; not multi-patient significance'})
 pd.DataFrame(tests).to_csv(TAB/'T13_region_descriptive_tests.csv',index=False)
 # Frozen legacy result must reproduce exactly; it is a separate phenotype.
 base=ledger[ledger.scope.eq('Section3')].set_index('zone');assert [int(base.loc[g,'CD8_n']) for g in groups]==[71,27,77];assert [int(base.loc[g,'old_EarlyAny4_n']) for g in groups]==[34,6,18]
 f,axes=plt.subplots(1,2,figsize=(11.8,4.9));zz=z[z.section_id.eq(3)];colors={'1_Adv_ELS_Aggregate':'#d5e5f4','2_Adv_B_Enriched_Mild':'#e3eee4','3_Adv_NonAggregate':'#e5e7eb','4_Media':'#f5e6d8','5_Plaque_Intima':'#ebdfe8'}
 for zone,x in zz.groupby('blind_zone'):axes[0].scatter(x.x_mm,x.y_mm,s=1,color=colors[zone],rasterized=True)
 axes[0].scatter(main.x_mm,main.y_mm,s=12,color='#6b7280',label=f'Strict CD8 (n={len(main)})');c=main[main.C2_predicted];axes[0].scatter(c.x_mm,c.y_mm,s=75,facecolors='none',edgecolors='#c44147',linewidth=1.5,label=f'Conditional C2 candidates (n={len(c)})')
 axes[0].set(aspect='equal',xlabel='mm',ylabel='mm',title='A  Severe donor, section 3; frozen regions');axes[0].legend(fontsize=8,loc='lower left')
 labels=['ELS','Non-aggregate\nadventitia','Plaque/intima'];x=np.arange(3)
 for off,col,lab,field in [(-.19,'#1b3b6f','Conditional C2 candidate','predicted_C2_pct'),(.19,'#bac7d8','Legacy EarlyAny4','old_EarlyAny4_pct')]:
  yy=[float(base.loc[g,field]) for g in groups];bars=axes[1].bar(x+off,yy,.36,color=col,label=lab)
  for i,(bar,g) in enumerate(zip(bars,groups)):
   num=int(base.loc[g,'predicted_C2_n' if off<0 else 'old_EarlyAny4_n']);den=int(base.loc[g,'CD8_n']);axes[1].text(bar.get_x()+bar.get_width()/2,bar.get_height()+1.2,f'{num}/{den}',ha='center',fontsize=9)
 axes[1].set(xticks=x,xticklabels=labels,ylabel='% of frozen strict CD8',ylim=(0,60),title='B  Identity-specific recount; n = 1 donor');axes[1].legend(fontsize=8,loc='upper right');f.tight_layout();savefig(f,'Fig02_frozen_region_candidate_recount')
 out={'arm':PREFIX or 'full_depth_TNK','identity_frozen_before_regional_comparison':True,'frozen_primary_region_counts':ledger[ledger.scope.eq('Section3')].to_dict('records'),'all_sections_C2':int(s.C2_predicted.sum()),'section3_C2':int(main.C2_predicted.sum()),'fisher_tests':tests,'legacy_counts_reproduced':True,'interpretation':'Report C2 candidates separately from old EarlyAny4; sparse counts and incomplete recovery do not estimate true C2 abundance or absence.'}
 dump(RUN/f'{PREFIX}regional_summary.json',out);print(json.dumps(out,ensure_ascii=False,indent=2))
else:raise ValueError(sys.argv[1])
