from common import *
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=pd.read_csv(TAB/'T05_patient_state_counts_scores_depth_coverage.csv');s=s[s['mode']=='primary_score_ge0.5'];n=s.pivot(index='patient',columns='state',values='n');c=s[s.state=='C2'].set_index('patient').loc[n.index]
fig,ax=plt.subplots(1,3,figsize=(15,5),gridspec_kw={'width_ratios':[1,1,1.25]})
for a,state,col in [(ax[0],'C2','#356d9a'),(ax[1],'GZMK','#dc9a3c')]:
 a.bar(n.index,n[state],color=col);a.tick_params(axis='x',rotation=90);a.set_title(state+' cells (score >=0.5)');a.set_ylabel('Cells per anonymous patient')
 for i,v in enumerate(n[state]):a.text(i,v+.3 if state=='C2' else v+10,str(int(v)),ha='center',fontsize=8)
ax[0].axhline(8,color='grey',ls=':',label='candidate8');ax[0].axhline(10,color='black',ls='--',label='locked10')
ax[0].set_ylim(0,25);ax[0].legend(fontsize=8,loc='upper left')
points=c[c.n>0];sc=ax[2].scatter(points.n,points.detected_shared_genes,c=points.RNA_UMI_original_median,cmap='viridis')
offset={'P01':(6,-18),'P03':(8,-2),'P10':(-20,12)}
for p,r in points.iterrows():ax[2].annotate(p,(r.n,r.detected_shared_genes),xytext=offset.get(p,(4,4)),textcoords='offset points',fontsize=8)
ax[2].set(xlabel='C2 cells (score >=0.5)',ylabel='Shared genes detected in pooled C2',title='C2 RNA quantity and coverage',xlim=(0,22),ylim=(900,6200));fig.colorbar(sc,ax=ax[2],label='Median original UMI / C2 cell',shrink=.8)
fig.text(.5,.012,'GSE309462 core3999; n=12 patients; descriptive counts; Seurat5.5.1; Stage B v1',ha='center',fontsize=8);fig.tight_layout(rect=[0,.05,1,1])
for ext in ['png','pdf','svg']:fig.savefig(FIG/('F01_patient_coverage.'+ext),dpi=180,bbox_inches='tight')
plt.close(fig)
