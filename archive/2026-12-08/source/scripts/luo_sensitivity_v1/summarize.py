"""Compact numerical evidence for interpretation; no new research computations."""
from pathlib import Path
import json
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote';T=ROOT/'results/tables/LUO_UPSTREAM_SENSITIVITY_v1'
g=pd.read_csv(T/'branch_summary_metrics.csv').set_index('branch');w=pd.read_csv(D/'within_group_metrics.csv');c=pd.read_csv(D/'matched_contrasts.csv');ctx=pd.read_csv(D/'cell_context.csv')
base='H_sample30_original';rows=[]
for field in ['dataset','sample_batch']:
 b=w[(w.branch==base)&(w.group_field==field)].set_index('group').silhouette_original_labels
 for name in g.index:
  x=w[(w.branch==name)&(w.group_field==field)].set_index('group').silhouette_original_labels
  diff=(x-b).dropna()
  rows.append(dict(branch=name,unit=field,eligible=len(diff),increased=int((diff>1e-9).sum()),decreased=int((diff< -1e-9).sum()),median_delta=diff.median()))
pd.DataFrame(rows).to_csv(T/'within_group_change_summary.csv',index=False)
fx=pd.read_csv(D/'all_gene_cluster_sample_effects.csv.gz');positive=fx[fx.positive_consistent]
selected=positive[positive.gene.isin(['TCF7','LEF1','SELL','CCR7','IL7R','NKG7','GZMB','MKI67','TRDC','LYZ'])]
selected.to_csv(T/'key_positive_markers.csv',index=False)
depth=pd.read_csv(D/'depth_association.csv');depth['abs_spearman']=depth.spearman.abs()
depthsum=depth.groupby(['branch','qc']).abs_spearman.agg(['max','median']);depthsum.to_csv(T/'depth_association_summary.csv')
features={p.stem:set(pd.read_csv(p).gene) for p in (D/'features').glob('*.csv')}
frows=[]
for a in features:
 for b in features:
  if a<b:frows.append(dict(a=a,b=b,intersection=len(features[a]&features[b]),union=len(features[a]|features[b])))
pd.DataFrame(frows).to_csv(T/'HVG_overlap.csv',index=False)
warnings=(D/'compute_stderr.log').read_text(errors='replace')
war=dict(iteration_limit_messages=warnings.count('iteration limit reached'),nan_messages=warnings.count('NaNs produced'),alternation_limit_messages=warnings.count('alternation limit reached'),native_backend_calls=warnings.count('Falling back to native'))
(T/'SCT_warning_summary.json').write_text(json.dumps(war,indent=2))
print('BRANCHES\n'+g.round(4).to_string())
print('\nMATCHED CONTRASTS\n'+c.round(4).to_string(index=False))
print('\nWITHIN GROUP CHANGES\n'+pd.DataFrame(rows).round(4).to_string(index=False))
print('\nDEPTH\n'+depthsum.round(3).to_string())
print('\nHVG\n'+pd.DataFrame(frows).to_string(index=False))
print('\nSCT WARNINGS '+json.dumps(war))
print('\nSCT AUDIT '+(D/'SCT_model_audit.json').read_text())
print('\nPOSITIVE TCF7 RELATED\n'+selected[selected.gene.isin(['TCF7','LEF1','CCR7'])][['branch','cluster','gene','cells','matched_batches','sources','median_log2CPM_difference']].round(3).to_string(index=False))
