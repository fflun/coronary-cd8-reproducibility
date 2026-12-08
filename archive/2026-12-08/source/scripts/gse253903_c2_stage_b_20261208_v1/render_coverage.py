from common import *
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=pd.read_csv(TAB/'T05_patient_state_counts_scores_depth_coverage.csv');s=s[s['mode']=='primary_score_ge0.5'];n=s.pivot(index='patient',columns='state',values='n');c=s[s.state=='C2'].set_index('patient').loc[n.index]
fig,ax=plt.subplots(1,3,figsize=(15,5))
for a,state,col in [(ax[0],'C2','#356d9a'),(ax[1],'GZMK','#dc9a3c')]:
 a.bar(n.index,n[state],color=col);a.tick_params(axis='x',rotation=90);a.set_title(state+' cells (score >=0.5)');a.set_ylabel('Cells per anonymous patient');a.set_ylim(0,n[state].max()*1.25)
 for i,value in enumerate(n[state]):a.text(i,value+n[state].max()*.02,str(int(value)),ha='center',fontsize=8)
ax[0].axhline(8,color='grey',ls=':',label='candidate 8');ax[0].axhline(10,color='black',ls='--',label='candidate 10');ax[0].legend(fontsize=8,loc='upper right')
sc=ax[2].scatter(c.n,c.detected_shared_genes,c=c.RNA_UMI_original_median,cmap='viridis')
offset={'P01':(5,8),'P02':(8,-8),'P03':(-24,8),'P04':(15,9),'P05':(-34,-3),'P06':(5,-10),'P07':(6,5),'P08':(15,-15),'P09':(8,8),'P10':(5,-12),'P11':(5,-8),'P12':(5,7)}
for p,r in c.iterrows():ax[2].annotate(p,(r.n,r.detected_shared_genes),xytext=offset[p],textcoords='offset points',fontsize=8,arrowprops={'arrowstyle':'-','lw':.4,'color':'grey'})
ax[2].set(xlabel='C2 cells (score >=0.5)',ylabel='Shared genes detected in pooled C2',title='C2 quantity and RNA coverage');fig.colorbar(sc,ax=ax[2],label='Median original UMI per C2 cell',shrink=.8)
fig.tight_layout(rect=[0,.05,1,1]);fig.text(.5,.005,'GSE253903 core2698; 12 anonymous patients; observed RNA / descriptive only; Seurat5.5.1; Stage B v1',ha='center',fontsize=7)
for ext in ['png','svg','pdf']:fig.savefig(FIG/('F01_patient_coverage.'+ext),dpi=180,bbox_inches='tight')
plt.close(fig)
