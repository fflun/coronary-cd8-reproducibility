"""Planned conditional depth retention from saved tables, no expression/model read."""
import csv,json,collections
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2];T='HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01';W=R/'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'
def rd(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
rows=[];reasons=collections.Counter();totals=collections.Counter()
for i in range(1,13):
 data=rd(W/f'remote_final/outputs/Sample{i}/cell_entry_evidence.csv')
 for row in data:
  if row['CD8_boundary']=='True':reasons[row['entry_reason_v1']]+=1
 for q in range(1,5):
  sub=[x for x in data if x['nFeature_quartile_QC_reference']==str(q)]
  b=[x for x in sub if x['old_entry']=='CD8B_SUPPORTED'];a=[x for x in sub if x['old_entry']=='CD8A_ONLY_COMPATIBLE']
  d=dict(sample=f'Sample{i}',quartile=q,n_technical=len(sub),old_B=len(b),new_core=sum(x['CD8_core']=='True' for x in b),old_A=len(a),new_A_extended=sum(x['CD8_extended']=='True' for x in a))
  d['core_retention_among_old_B']=d['new_core']/d['old_B'] if d['old_B'] else 'NA'
  d['A_retention_among_old_A']=d['new_A_extended']/d['old_A'] if d['old_A'] else 'NA'
  for state in ('MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED'):
   prior=[x for x in b if x['old_state']==state];d['old_B_'+state]=len(prior);d['core_'+state]=sum(x['CD8_core']=='True' for x in prior)
  assert d['new_core']<=d['old_B'] and d['new_A_extended']<=d['old_A'];rows.append(d)
with (R/f'results/tables/{T}_conditional_depth_retention_v1.csv').open('x',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
pooled=[]
for q in range(1,5):
 sub=[x for x in rows if x['quartile']==q];a=sum(x['old_B'] for x in sub);b=sum(x['new_core'] for x in sub)
 pooled.append(dict(quartile=q,old_B=a,core=b,retention=b/a if a else None))
with (W/'summary/depth_and_boundary_summary.json').open('x',encoding='utf-8') as f:json.dump(dict(boundary_reason_counts=dict(reasons),pooled_B_conditional_retention=pooled,interpretation='Conditional retention among prior B-support cells, not a calibrated detection-bias estimate. Whole-tissue depth composition is not the same as QC retention.'),f,indent=2)
quality=rd(R/f'results/tables/{T}_quality_distributions_v1.csv')
fig,axes=plt.subplots(1,2,figsize=(12,4.5));plt.rcParams['font.family']='DejaVu Sans'
for route,col,offset,label in [('CD8_CORE','#426B98',-.12,'Core'),('CD8_EXTENDED_ONLY','#BD8444',.12,'Extended-only')]:
 ss=[next(x for x in quality if x['sample']==f'Sample{i}' and x['route']==route and x['metric']=='nFeature') for i in range(1,13)]
 med=np.array([float(x['median']) for x in ss]);lo=np.array([float(x['p25']) for x in ss]);hi=np.array([float(x['p75']) for x in ss])
 axes[0].errorbar(np.arange(1,13)+offset,med,yerr=np.vstack((med-lo,hi-med)),fmt='o',capsize=3,color=col,label=label)
axes[0].set(xticks=np.arange(1,13),xlabel='Source sample',ylabel='Detected genes',title='nFeature median and IQR (not confidence intervals)');axes[0].legend();axes[0].set_ylim(bottom=0)
axes[1].bar(range(1,5),[100*x['retention'] for x in pooled],color='#426B98');axes[1].set(xticks=range(1,5),xlabel='Within-sample nFeature quartile',ylabel='% retained among old B-supported entry',ylim=(0,105),title='QC retention conditional on prior CD8B support')
for x in pooled:axes[1].text(x['quartile'],100*x['retention'],f"{x['core']}/{x['old_B']}",ha='center',va='bottom',fontsize=9)
fig.text(.01,.015,'GSE309462 | independent QC v1 | source-level and descriptive pooled summaries | no clinical test',fontsize=8)
fig.tight_layout(rect=(0,.045,1,.98));fig.savefig(R/f'results/figures/{T}_quality_and_conditional_retention_v1.png',dpi=200);plt.close(fig)
print(json.dumps(dict(boundary_reasons=dict(reasons),conditional_depth=pooled),indent=2))
