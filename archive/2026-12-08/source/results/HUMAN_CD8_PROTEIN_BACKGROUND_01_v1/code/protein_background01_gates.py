from protein_background01_control import *
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from datetime import datetime,timezone
cfg=json.loads((W/'config.json').read_text());pts=cfg['patients'];markers=['CD45RA','CD45RO','CCR7']
tt=pd.concat([pd.read_csv(W/'patients'/p/'thresholds.csv') for p in pts],ignore_index=True)
pm=pd.concat([pd.read_csv(W/'patients'/p/'mixture_parameters.csv') for p in pts],ignore_index=True)
bic=pd.concat([pd.read_csv(W/'patients'/p/'BIC.csv') for p in pts],ignore_index=True)
conv=[]
for _,r in tt.iterrows():
 key=f'Vallejo_{r.marker}' if r.method=='Vallejo' else f'TR_{r.marker}_{r.k}'
 q=pm[(pm.patient==r.patient)&(pm.fit==key)];eps=1e-8 if r.method=='Vallejo' else .01
 conv.append(len(q)==r.k and np.isfinite(q.mu).all() and (q.sd>0).all() and abs(q['lambda'].sum()-1)<1e-8 and np.isfinite(q.convergence_delta_original.iloc[0]) and q.convergence_delta_original.iloc[0]<=eps)
tt['converged']=conv;tt['usable_model_gate']=tt.converged & tt.within_observed_range & np.isfinite(tt.threshold_CLR_ln)
for name,d in [('thresholds_qualified',tt),('mixture_parameters',pm),('BIC',bic)]:d.to_csv(W/'tables'/f'{name}.csv',index=False)
thresholds=[];lookup={}
for pt in pts:
 for method in ['TR','Vallejo']:
  for m in markers:
   q=tt[(tt.patient==pt)&(tt.marker==m)&tt.usable_model_gate]
   if method=='TR':q=q[(q.method=='ThresholdR')&(q.kind=='3SD')&(q.native_BIC_eligible==True)].sort_values('k')
   else:q=q[(q.method=='Vallejo')&(q.kind=='intersection')]
   v=float(q.threshold_CLR_ln.iloc[0]) if len(q) else np.nan;lookup[(pt,method,m)]=v
   thresholds.append(dict(patient_unit=pt,scheme=method,marker=m,threshold=v,k=int(q.k.iloc[0]) if len(q) else np.nan,status='OPERATIONAL_NOT_VALIDATED_NEGATIVE' if len(q) else 'NO_VALID_GATE'))
th=pd.DataFrame(thresholds);th.to_csv(W/'tables/selected_thresholds.csv',index=False)
d=pd.read_csv(W/'remote/export02/target_CLR.csv.gz');fd=pd.read_csv(W/'remote/export02/fit_CLR.csv.gz')
assert len(d)==13330 and d.cell_key.is_unique
# Independent normalization check against original denominator export, not RNA.
den=pd.read_csv(ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/all_ADT_depth_denominator.csv.gz').set_index('source_cell_key')
raw=pd.read_csv(W/'remote/export02/target_raw_ADT.csv.gz').set_index('cell_key').loc[d.cell_key]
err=[]
for m,rawid in [('CD45RA','CD45RA'),('CD45RO','CD45RO'),('CCR7','CCR7.1')]:
 vals=np.log1p(raw[rawid].to_numpy()/den.loc[d.source_cell_key,'CLR_denominator'].to_numpy());err.append(float(np.max(np.abs(vals-d[m].to_numpy()))))
assert max(err)<1e-10
rows=[]
for _,r in d.iterrows():
 q=dict(cell_key=r.cell_key,patient_unit=r.patient_unit)
 for method in ['TR','Vallejo']:
  t={m:lookup[(r.patient_unit,method,m)] for m in markers};valid=all(np.isfinite(list(t.values())))
  q[method+'_Tcm']=valid and r.CCR7>t['CCR7'] and r.CD45RA<=t['CD45RA'] and r.CD45RO>t['CD45RO']
  q[method+'_Tcm_gate_resolved']=valid
  if method=='TR':
   q['TR_naive']=valid and r.CCR7>t['CCR7'] and r.CD45RA>t['CD45RA'] and r.CD45RO<=t['CD45RO'];q['TR_naive_gate_resolved']=valid
   q['TR_CCR7']=np.isfinite(t['CCR7']) and r.CCR7>t['CCR7'];q['TR_CCR7_gate_resolved']=np.isfinite(t['CCR7'])
 rows.append(q)
g=pd.DataFrame(rows);g.to_csv(W/'tables/cell_backgrounds.csv.gz',index=False)
# Save gates before inspecting any RNA group effects; frozen labels only used for coverage below.
put(W/'receipts/gates_locked.json',dict(utc=datetime.now(timezone.utc).isoformat(),cells_sha256=sha(W/'tables/cell_backgrounds.csv.gz'),thresholds_sha256=sha(W/'tables/selected_thresholds.csv'),plan_sha256=sha(W/'inputs/gating_analysis_lock.json'),RNA_group_effects_inspected=False,normalization_max_abs_error=max(err)))
f=pd.read_csv(W/'inputs/cells.csv');z=g.merge(f[['cell_key','layer']],on='cell_key',validate='one_to_one');counts=[]
for b in ['TR_Tcm','TR_naive','TR_CCR7','Vallejo_Tcm']:
 for pt in pts:
  q=z[(z.patient_unit==pt)&z[b]];a=int(q.layer.isin(['A','B']).sum());n=len(q)-a;resolved=bool(z.loc[z.patient_unit==pt,b+'_gate_resolved'].iloc[0]);eligible=resolved and min(a,n)>=5
  counts.append(dict(branch=b,patient_unit=pt,gate_resolved=resolved,A=int((q.layer=='A').sum()),B=int((q.layer=='B').sum()),C=int((q.layer=='C').sum()),U=int((q.layer=='U').sum()),AB=a,nonAB=n,eligible=eligible,reason='ELIGIBLE' if eligible else 'NO_VALID_GATE' if not resolved else 'SYMMETRIC_CELL_COVERAGE_LT5'))
pd.DataFrame(counts).to_csv(W/'tables/patient_group_counts.csv',index=False)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
for page,start in enumerate(range(0,len(pts),6),1):
 batch=pts[start:start+6];fig,axes=plt.subplots(len(batch),3,figsize=(13,3*len(batch)),squeeze=False)
 for i,pt in enumerate(batch):
  q=d[d.patient_unit==pt];fit=fd[fd.sampleID==q.sampleID.iloc[0]]
  for j,m in enumerate(markers):
   ax=axes[i,j];hi=max(fit[m].max(),q[m].max());bins=np.linspace(0,hi,65)
   ax.hist(fit[m],bins=bins,density=True,alpha=.3,color='#7e8e9e',label='All nonzero ADT cells')
   ax.hist(q[m],bins=bins,density=True,histtype='step',color='#143b57',label='Frozen CD8')
   for method,color,style in [('TR','#c95135','-'),('Vallejo','#208f85','--')]:
    v=lookup[(pt,method,m)]
    if np.isfinite(v):ax.axvline(v,color=color,ls=style,label=f'{method}={v:.3f}')
   ax.set_title(f'{pt} | {m} | n={len(q)}');ax.set_xlabel('Nonisotype CLR (natural log)');ax.set_ylabel('Density');ax.legend(fontsize=7)
 fig.suptitle('GSE314596 protein gates | patient-specific full source fit; frozen CD8 overlay\nThresholdR 9b639507 + Vallejo reconstruction; no RNA-derived gate',fontsize=13)
 fig.tight_layout(rect=(0,.01,1,.96));fig.savefig(W/'figures'/f'gate_distributions_{page}.png',dpi=135);fig.savefig(W/'figures'/f'gate_distributions_{page}.pdf');plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(11,4.5));normed=[]
for _,r in d.iterrows():
 t={m:lookup[(r.patient_unit,'TR',m)] for m in markers}
 if all(np.isfinite(list(t.values()))):normed.append([r.CD45RA-t['CD45RA'],r.CCR7-t['CCR7'],r.CD45RO>t['CD45RO']])
a=np.array(normed)
for k,ro in enumerate([0,1]):
 ix=a[:,2]==ro;ax[k].scatter(a[ix,0],a[ix,1],s=2,alpha=.25,c='#246e8f');ax[k].axvline(0,c='#bf4b37');ax[k].axhline(0,c='#bf4b37');ax[k].set_title('CD45RO '+('positive' if ro else 'negative'));ax[k].set_xlabel('CD45RA CLR minus patient gate');ax[k].set_ylabel('CCR7 CLR minus patient gate')
fig.suptitle('GSE314596 | measured protein quadrants; model-derived gates, no biological positivity claim');fig.tight_layout();fig.savefig(W/'figures/protein_quadrants.png',dpi=160);plt.close(fig)
print(pd.DataFrame(counts).groupby('branch')[['AB','nonAB','eligible','gate_resolved']].sum().to_string())
