"""Presentation-only repair from saved verified tables; never reruns scores or tests."""
from pathlib import Path
import os,sys,json,hashlib,shutil
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_PAULI_CLINICAL_01_v1/run01'
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
paths=[RUN/'tables/patient_endpoints.csv',RUN/'tables/all_8_tests_with_BH.csv'];pre={str(p):sha(p) for p in paths}
pp=pd.read_csv(paths[0]);tt=pd.read_csv(paths[1]);features=list(json.loads((RUN/'inputs/config.json').read_text(encoding='utf-8'))['programs'])
names={'A_pct':'A / CD8 (%)','B_pct':'B / CD8 (%)','D_memory_progenitor_associated':'Memory / progenitor','D_cytotoxic':'Cytotoxic','D_exhaustion_associated':'Exhaustion-associated','D_MYC':'MYC','D_central_memory':'Central memory','D_Tpex':'Tpex-associated'}
for file,cols,shape in [('01_AB_proportions_v2',['A_pct','B_pct'],(1,2)),('02_six_programs_v2',features,(2,3))]:
 fig,axes=plt.subplots(*shape,figsize=(13,6.5) if shape==(1,2) else (17,12.5),squeeze=False)
 for ax,k in zip(axes.flat,cols):
  r=tt[tt.endpoint==k].iloc[0]
  for x,(group,color) in enumerate([('stable','#286692'),('unstable','#bb6245')]):
   d=pp[pp.stability==group].sort_values('patient',key=lambda s:s.str.extract(r'(\d+)')[0].astype(int));g=d[d[k].notna()];missing=d[d[k].isna()]
   offsets=np.linspace(-.32,.32,len(g)) if len(g)>1 else [0.]
   for j,((_,row),off) in enumerate(zip(g.iterrows(),offsets)):
    ax.scatter(x+off,row[k],color=color,s=30,zorder=3)
    ax.annotate(row.patient[3:],(x+off,row[k]),xytext=(0,6+(j%2)*7),ha='center',textcoords='offset points',fontsize=8)
   if len(g):ax.hlines(g[k].median(),x-.36,x+.36,color=color,lw=2,zorder=2)
   ax.text(x,.015,'NA: '+(','.join(missing.patient.str[3:]) if len(missing) else 'none'),transform=ax.get_xaxis_transform(),ha='center',fontsize=8)
  ax.set_title(f"{names[k]}\nn(S/U)={int(r.n_stable)}/{int(r.n_unstable)}; P={r.p:.4g}; BH q={r.q:.4g}\nMedian difference (U-S)={r.median_difference:+.4g}",fontsize=11,pad=14)
  ax.set_xticks([0,1],['Stable','Unstable']);ax.set_xlim(-.6,1.6);ax.margins(y=.22);ax.grid(axis='y',alpha=.18);ax.spines[['top','right']].set_visible(False)
 fig.suptitle('Pauli: plaque stability and frozen CD8 states',fontsize=18,y=.985)
 fig.text(.02,.015,'Author final H5AD; approved 752-cell broad CD8 entry. Each dot = one patient; labels = CAR ID; horizontal lines = group medians.\nTwo-sided Mann-Whitney U (auto; ties/continuity recorded); BH families: 2 proportions / 6 programs. v1, layout v2 | 2026-10-17',fontsize=9)
 fig.tight_layout(rect=[0,.065,1,.95],h_pad=3)
 for ext in ['png','pdf']:fig.savefig(RUN/'figures'/(file+'.'+ext),dpi=160)
 plt.close(fig)
fig,ax=plt.subplots(figsize=(12,8));ax.axis('off')
cols=['patient','stability','N_CD8','n_A','n_B','n_C','n_U','n_AB'];values=pp[cols].astype(str).values.tolist()
t=ax.table(cellText=values,colLabels=['Patient','Stability','CD8 N','A','B','C','U','A+B'],cellLoc='center',loc='center');t.auto_set_font_size(False);t.set_fontsize(11);t.scale(1,1.65)
for (i,j),cell in t.get_celld().items():
 if i==0:cell.set_facecolor('#e1e9f2');cell.set_text_props(weight='bold')
 elif i%2==0:cell.set_facecolor('#f5f7fa')
ax.set_title('All 17 patients retained: frozen CD8 entry and A/B coverage',fontsize=16,pad=20)
fig.text(.04,.035,'Source: approved author-context Plaque CD8 entry (752); 46 conflict-alert cells isolated before analysis.\nCounts, not independent sample replicates. No new cell-count threshold. v1 | 2026-10-17',fontsize=10)
fig.tight_layout(rect=[0,.09,1,.95])
for ext in ['png','pdf']:fig.savefig(RUN/'figures'/('03_patient_coverage.'+ext),dpi=160)
plt.close(fig)
assert all(sha(Path(p))==v for p,v in pre.items())
(RUN/'receipts/presentation_repair.json').write_text(json.dumps({'utc':datetime.now(timezone.utc).isoformat(),'reason':'Initial stats boxes obscured several high-value points and zero-value patient labels crowded; moved stats outside axes and widened deterministic horizontal spacing.','old_figures_preserved':True,'new_figures':['01_AB_proportions_v2','02_six_programs_v2','03_patient_coverage'],'scientific_tables_unchanged':pre,'no_tests_or_scores_recomputed':True},ensure_ascii=False,indent=2),encoding='utf-8')
print('PRESENTATION_ONLY_COMPLETE')
