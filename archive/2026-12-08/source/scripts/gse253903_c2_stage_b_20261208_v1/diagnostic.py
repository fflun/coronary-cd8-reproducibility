from common import *
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d=pd.read_csv(TAB/'T03_all2698_blind_predictions_and_markers.csv.gz')
genes=['TCF7','CCR7','SELL','GZMK','GZMB','PRF1','NKG7']
d['seven_gene_evaluable']=d[genes].notna().all(axis=1)
d['early_three_detected_n']=d[genes[:3]].gt(0).sum(axis=1)
d['seven_gene_condition']=d.seven_gene_evaluable&d.early_three_detected_n.ge(2)&d[genes[3:]].eq(0).all(axis=1)
# Export all raw counts and every score, never reinterpret missing as zero or alter labels.
d.to_csv(TAB/'T15_seven_gene_diagnostic_all_cells_full_predictions.csv.gz',index=False)
rows=[];labels=[];depth=[]
for p in ['ALL']+sorted(d.patient.unique()):
 z=d if p=='ALL' else d[d.patient==p];eligible=z[z.seven_gene_evaluable];c=eligible[eligible.seven_gene_condition]
 for mode in ['all_winners','score_ge0.5']:
  gz=z['cd8_predicted.id'].eq('GZMK')&(z.high_confidence if mode=='score_ge0.5' else True)
  num=int((gz&z.seven_gene_condition).sum());den=int((gz&z.seven_gene_evaluable).sum())
  rows.append(dict(patient=p,mode=mode,all_core_n=len(z),evaluable_n=len(eligible),unevaluable_n=len(z)-len(eligible),evaluable_patients=eligible.patient.nunique(),condition_n=len(c),condition_patients=c.patient.nunique(),condition_score_ge0_5_n=int(c.high_confidence.sum()),condition_GZMK_n=num,all_GZMK_n=int(gz.sum()),evaluable_GZMK_n=den,condition_GZMK_over_all_condition=num/len(c) if len(c) else None,condition_GZMK_over_all_GZMK=num/den if den else None,denominator_note='First ratio denominator = all evaluable condition-positive cells at any score; second = evaluable GZMK winners in this mode. Missing genes are unevaluable.'))
  lab=c['cd8_predicted.id'] if mode=='all_winners' else c.state_primary
  for label,n in lab.value_counts().items():labels.append(dict(patient=p,mode=mode,label=label,n=int(n),condition_n=len(c),fraction=n/len(c) if len(c) else None))
  for subgroup,idx in [('condition_GZMK',gz&z.seven_gene_condition),('condition_nonGZMK',~gz&z.seven_gene_condition)]:
   zz=z[idx];r=dict(patient=p,mode=mode,subgroup=subgroup,n=len(zz))
   for col in ['cd8_prediction.score.max','tnk_prediction.score.max','RNA_UMI_original','RNA_nFeature_original']:
    for quant,qn in [(.25,'q25'),(.5,'median'),(.75,'q75')]:r[col+'_'+qn]=float(zz[col].quantile(quant)) if len(zz) else None
   depth.append(r)
pd.DataFrame(rows).to_csv(TAB/'T16_seven_gene_patient_and_total_denominators.csv',index=False)
pd.DataFrame(labels,columns=['patient','mode','label','n','condition_n','fraction']).to_csv(TAB/'T17_seven_gene_condition_all_prediction_labels.csv',index=False)
pd.DataFrame(depth).to_csv(TAB/'T18_seven_gene_condition_scores_depth.csv',index=False)
c=d[d.seven_gene_condition];footer='GSE253903 core2698 / 12 anonymous patients; raw integer RNA; descriptive only; Seurat5.5.1; Stage B v1'
def save(fig,name):
 fig.text(.5,.005,footer,ha='center',fontsize=7)
 for ext in ['png','svg','pdf']:fig.savefig(FIG/(name+'.'+ext),dpi=180,bbox_inches='tight')
 plt.close(fig)
fig,ax=plt.subplots(1,3,figsize=(15,4.6));p=pd.DataFrame(rows);p=p[(p.patient!='ALL')&(p['mode']=='all_winners')].set_index('patient');ax[0].bar(p.index,p.condition_n,color='#b5c7d8',label='All condition-positive');ax[0].bar(p.index,p.condition_GZMK_n,color='#d9973b',label='GZMK winner');ax[0].tick_params(axis='x',rotation=90);ax[0].set_title('7-gene condition by anonymous patient');ax[0].set_ylabel('Cells');ax[0].legend(fontsize=8)
if len(c):
 counts=c['cd8_predicted.id'].value_counts();ax[1].bar(counts.index,counts.values,color='#658aac');ax[1].set_ylabel('Condition-positive cells');ax[1].tick_params(axis='x',rotation=45);ax[1].set_title('Every conditional best label (all scores)')
 for label,col in [('GZMK','#d9973b'),('non-GZMK','#658aac')]:
  zz=c[c['cd8_predicted.id'].eq('GZMK')==(label=='GZMK')];ax[2].scatter(zz.RNA_UMI_original,zz['cd8_prediction.score.max'],label=label,color=col,alpha=.75,s=30)
 ax[2].set_xscale('log');ax[2].legend(fontsize=8)
else:
 for a in ax[1:]:a.text(.5,.5,'No condition-positive cells',ha='center')
ax[2].axhline(.5,color='grey',ls='--');ax[2].set(xlabel='Original RNA UMI / cell',ylabel='Conditional max score',title='Depth and confidence: descriptive, no causal test');fig.tight_layout(rect=[0,.05,1,1]);save(fig,'F05_seven_gene_diagnostic')
fig,ax=plt.subplots(1,3,figsize=(13,4.5))
for i,(col,title) in enumerate([('cd8_prediction.score.max','Conditional prediction score'),('RNA_UMI_original','Original UMI per cell'),('RNA_nFeature_original','Original detected features per cell')]):
 data=[d.loc[d.state_primary==s,col].to_numpy() for s in ['C2','GZMK','Low confidence']];keep=[j for j,a in enumerate(data) if len(a)]
 ax[i].boxplot([data[j] for j in keep],tick_labels=[['C2','GZMK','Low confidence'][j] for j in keep],showfliers=False);ax[i].set_title(title);ax[i].tick_params(axis='x',rotation=25)
fig.tight_layout(rect=[0,.05,1,1]);save(fig,'F06_scores_UMI_nFeature')
dump(RUN/'seven_gene_diagnostic_done.json',dict(pass_=True,time=now(),cells=len(d),evaluable=int(d.seven_gene_evaluable.sum()),condition_n=len(c),allwinner_GZMK_n=int(c['cd8_predicted.id'].eq('GZMK').sum()),highconfidence_GZMK_n=int((c['cd8_predicted.id'].eq('GZMK')&c.high_confidence).sum()),labels_changed=False,causality_or_error_proven=False,comparative_tests_performed=False))
print(pd.DataFrame(rows).query("patient=='ALL'").to_string(index=False))
