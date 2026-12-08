"""Layout-only overview and zoom from frozen exported coordinates."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2]/'results/HUMAN_CD8_PAGA_DPT_01_v1'
A=R/'remote/analysis'
d=pd.read_csv(A/'root_selection_coordinates.csv').merge(pd.read_csv(R/'inputs/cells.csv')[['cell_key','cluster']],on='cell_key',validate='one_to_one')
roots=pd.read_csv(A/'roots.csv')
out=R/'layout_v2/root_selection_overview_zoom.png'
assert not out.exists()
fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained')
colors=['#4878A8','#248B3E','#C3B735','#F55D7B','#AE337B','#53C9E5']
for ax in axs:
 for c,g in d.groupby('cluster'):
  ax.scatter(g.DC1,g.DC2,s=9,c=colors[int(c)],label=f'C{c}',alpha=.65)
 ax.scatter(roots.DC1,roots.DC2,s=85,c='black',marker='*',zorder=5)
 ax.set_xlabel('Oriented nontrivial DC1');ax.set_ylabel('Oriented DC2')
axs[0].set_title('k15 diffusion space | all 2678 non-C6 cells');axs[0].legend(fontsize=8)
axs[1].set_xlim(.0035,.0043);axs[1].set_ylim(-.0025,-.0018);axs[1].set_title('Zoom: fixed C1 memory-endpoint roots')
for r,offset in zip(roots.itertuples(),[(-55,-35),(-60,40),(40,25)]):
 axs[1].annotate(f'root {r.root}\n{r.patient.split("::")[-1]}',(r.DC1,r.DC2),xytext=offset,textcoords='offset points',arrowprops={'arrowstyle':'-','lw':.8},fontsize=9)
fig.suptitle('GSE253903 | exploratory anchors; coordinates and roots unchanged',fontsize=12)
fig.savefig(out,dpi=180);plt.close(fig)
print(out)
