"""Four frozen figure classes from completed local estimates. No recalculation of scientific effects."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import pandas as pd,numpy as np,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_ADT_COMPARE_01_v1/run01';TAB=OUT/'tables';FIG=OUT/'figures'
F=['CD8A.1','CD4.1','CD45RA','CD45RO','CCR7.1','SELL.1','IL7R.1','CD27.1','CD28.1','PDCD1.1','TIGIT.1','LAG3.1','HAVCR2.1','CTLA4.1','TNFRSF9.1','KLRD1.1','KLRF1.1','NCAM1.1','SLAMF6.1']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':11,'figure.facecolor':'white'})
z=pd.read_csv(TAB/'same_cell_combination_values.csv');trace=pd.read_csv(TAB/'reference_trace.csv');e=pd.read_csv(TAB/'candidate_marker_effects.csv');s=pd.read_csv(TAB/'cohort_summary.csv');u=pd.read_csv(TAB/'unit_effects.csv');loo=pd.read_csv(TAB/'leave_one_unit_out_evaluable_v2.csv')
p99=set(pd.read_csv(TAB/'P99_membership.csv').barcode);full=pd.read_csv(TAB/'full101_distribution_membership.csv');records=[]
wide={k:g.pivot(index='barcode',columns='source_feature',values='value') for k,g in z.groupby('layer_kind')}
def save(fig,name,cls,scope):
    p=FIG/(name+'.png');assert not p.exists();fig.savefig(p,dpi=160,bbox_inches='tight');plt.close(fig);records.append(dict(path=p.relative_to(ROOT).as_posix(),figure_class=cls,scope=scope,source='GSE314596; original ADT CSV; HUMAN-ADT-COMPARE-01 v1',visual_QA='PENDING'))
groups={'C':sorted(p99)}
for cmp in ['P','N','M','A']:groups[cmp]=sorted(set(trace.loc[trace.comparison==cmp,'reference_barcode']))
order=[('main','P'),('full5','P'),('main','N'),('same_cluster','N'),('main','M'),('same_cluster','M'),('main','A'),('same_cluster','A')]
fig,ax=plt.subplots(figsize=(15,10));matrix=np.array([[float(s[(s.view==v)&(s.comparison==c)&(s.marker==f)]['median'].iloc[0]) for v,c in order] for f in F]);cm=ListedColormap(['#4b6c8b','#ededed','#c7823b']);norm=BoundaryNorm([-1.5,-.5,.5,1.5],3);ax.imshow(np.sign(matrix),cmap=cm,norm=norm,aspect='auto')
for i,f in enumerate(F):
    for j,(v,c) in enumerate(order):
        l=loo[(loo.view==v)&(loo.comparison==c)&(loo.marker==f)];valid=l[l.LOO_evaluable];n=int(valid.direction_changed.astype(str).str.lower().eq('true').sum());label=f'LOO {n}/{len(valid)}' if len(valid) else 'LOO NA';ax.text(j,i,f'{matrix[i,j]:+.3f}\n{label}',ha='center',va='center',fontsize=8)
labels=[]
for v,c in order:
    a=s[(s.view==v)&(s.comparison==c)].iloc[0];labels.append(f'{v}\n{c}: C{a.candidate_n}/R{a.reference_n}/U{a.units_n}')
ax.set_xticks(range(8),labels,fontsize=8);ax.set_yticks(range(19),F);ax.set_title('Reference / predefined sensitivity directions (not evidence scores)\nGSE314596; equal-unit CLR median; blue <0, grey =0, orange >0; LOO = direction-change count; v1',pad=18);fig.tight_layout();save(fig,'04_reference_sensitivity_v2','reference_sensitivity','All 8 views; same-cluster N is single candidate/unit CASE_ONLY')
with (OUT/'logs/figure_inventory.json').open('x') as f:json.dump(records,f,indent=2)
print(json.dumps(dict(figures=len(records),classes=len(set(a['figure_class'] for a in records)),status='RENDERED_VISUAL_QA_PENDING')))
