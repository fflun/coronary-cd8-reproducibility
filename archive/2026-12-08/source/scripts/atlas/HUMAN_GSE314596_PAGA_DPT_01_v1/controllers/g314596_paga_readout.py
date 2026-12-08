"""Compact readout from immutable saved values; no scientific fitting."""
import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
from pathlib import Path
import itertools,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from g314596_paga_control import W,put,progress
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
A=W/'remote/analysis';F=W/'figures';F.mkdir(exist_ok=True)
cfg=json.loads((W/'inputs/config.json').read_text());states=cfg['state_ids']
pt=pd.read_csv(A/'k15/root2/all13330_dpt.csv',dtype={'cluster':str})
tr=pd.read_csv(A/'k15/root2/loess_values.csv.gz');win=pd.read_csv(A/'k15/root2/windows.csv');paths=pd.read_csv(A/'k15/paths.csv')
summary=pd.read_csv(W/'tables/percell_six_combination_summary.csv');assert summary.combo.nunique()==6
cor=pd.read_csv(W/'tables/percell_six_combination_concordance.csv');combos=[f'k{k}_root{r}' for k,r in itertools.product([15,30],[1,2,3])]
pages=0
with PdfPages(F/'GSE314596_PRIMARY_READOUT_v2.pdf') as pdf:
    fig,axs=plt.subplots(1,2,figsize=(11,5))
    for ax,k in zip(axs,[15,30]):
        w=pd.read_csv(A/f'k{k}/paga_matrix.csv',index_col=0).to_numpy();im=ax.imshow(w,vmin=0,vmax=1,cmap='viridis');ax.set(xticks=range(11),yticks=range(11),xticklabels=['C'+s for s in states],yticklabels=['C'+s for s in states],title=f'k{k} | PAGA v1.2 | 11 frozen states');fig.colorbar(im,ax=ax,shrink=.8,label='Connectivity (not P value)')
    fig.suptitle('GSE314596 | 13,330 CD8 / 26 samples | A 1,295 / B 1,624',fontsize=12)
    fig.text(.04,.02,'PCA30 frozen atlas coordinates; no reclustering. C6 naive/Tcm-like (n=1,435) retained. No arrows or lineage claim.',fontsize=9)
    fig.tight_layout(rect=[0,.05,1,.94]);pdf.savefig(fig);fig.savefig(F/'PAGA_matrix_overview.png',dpi=180);plt.close(fig);pages+=1
    fig,axs=plt.subplots(2,2,figsize=(11,8))
    for ax,xlim in zip(axs[0],[(0,1),(0,.12)]):
        for group,color in [('A','#AA3377'),('B','#4477AA')]:
            x=np.sort(pt.loc[pt['is_'+group],'DPT']);ax.step(x,np.arange(1,len(x)+1)/len(x),where='post',label=f'{group} n={len(x)}',color=color)
        ax.set(xlim=xlim,xlabel='Unchanged raw DPT',ylabel='Empirical cumulative fraction',title='Full range' if xlim[1]==1 else 'Display zoom 0–0.12; no rescaling');ax.legend()
    q=pt.groupby('cluster').DPT.quantile([0,.25,.5,.75,1]).unstack().reindex(states)
    ax=axs[1,0]
    for i,s in enumerate(states):ax.plot([q.loc[s,0],q.loc[s,1]],[i,i],color='#ccc');ax.plot([q.loc[s,.25],q.loc[s,.75]],[i,i],color='#4477AA',lw=4);ax.scatter(q.loc[s,.5],i,color='black',s=15)
    ax.set(yticks=range(11),yticklabels=['C'+s for s in states],xlabel='DPT: range / IQR / median',title='C8 tail occupies much of the scale')
    ax=axs[1,1]
    for group,color in [('A','#AA3377'),('B','#4477AA')]:
        z=summary[summary.group==group].set_index('combo').loc[combos];ax.plot(range(6),z['median'],marker='o',label=group,color=color)
    ax.set(xticks=range(6),xticklabels=combos,ylabel='Within-group DPT median',title='All six combinations; no significance test');ax.tick_params(axis='x',rotation=35);ax.legend()
    fig.suptitle('GSE314596 | DPT distribution and sensitivity | primary k15/root2 | not measured time')
    fig.tight_layout(rect=[0,0,1,.95]);pdf.savefig(fig);fig.savefig(F/'DPT_distribution_and_sensitivity.png',dpi=180);plt.close(fig);pages+=1
    fig,axs=plt.subplots(1,2,figsize=(12,5))
    c=pd.DataFrame(np.eye(6),index=combos,columns=combos)
    for z in cor.itertuples():c.loc[z.run1,z.run2]=c.loc[z.run2,z.run1]=z.spearman
    im=axs[0].imshow(c,vmin=0,vmax=1,cmap='viridis');axs[0].set(xticks=range(6),yticks=range(6),xticklabels=combos,yticklabels=combos,title='All-cell DPT rank concordance');axs[0].tick_params(axis='x',rotation=45)
    for i,j in itertools.product(range(6),repeat=2):axs[0].text(j,i,f'{c.iloc[i,j]:.3f}',ha='center',va='center',fontsize=7,color='white' if c.iloc[i,j]<.7 else 'black')
    fig.colorbar(im,ax=axs[0],shrink=.75)
    tab=win.pivot(index='path',columns='start',values='n');im=axs[1].imshow(np.log1p(tab),aspect='auto',extent=(0,.96,len(tab)-.5,-.5),cmap='magma');axs[1].set(yticks=range(len(tab)),yticklabels=tab.index,xlabel='Window start (width .05, step .01)',title='Primary path-window coverage; black=empty');fig.colorbar(im,ax=axs[1],shrink=.75,label='ln(1+n)')
    fig.suptitle('GSE314596 | sensitivity and denominators | overlapping paths/windows are not independent')
    fig.tight_layout(rect=[0,0,1,.94]);pdf.savefig(fig);fig.savefig(F/'concordance_and_window_coverage.png',dpi=180);plt.close(fig);pages+=1
    po=pd.read_csv(W/'tables/path_DPT_order_diagnostics.csv');po=po[po.combo=='k15_root2'].set_index('path')
    fig,ax=plt.subplots(figsize=(11,6));ax.axis('off')
    ax.text(.03,.99,'GSE314596 | primary k15/root2',fontsize=9,transform=ax.transAxes)
    ax.text(.03,.94,'A graph path is not a monotone developmental sequence',fontsize=16,weight='bold',transform=ax.transAxes)
    ax.text(.03,.82,'Primary k15/root2: maximum-DPT cells remain C6 in 9 of 10 path subsets.\nOnly the C6-to-C8 path reaches its named end at maximum DPT.\nDo not interpret the rightmost RNA/protein curve value as a terminal-state signature.',fontsize=12,va='top',transform=ax.transAxes)
    table=po.reset_index()[['path','max_DPT_state','state_medians_nondecreasing']]
    tbl=ax.table(cellText=table.astype(str).values,colLabels=['Path subset','State at maximum DPT','State medians monotone?'],bbox=[.03,.10,.94,.52]);tbl.auto_set_font_size(False);tbl.set_fontsize(10)
    ax.text(.03,.02,'All roots, states and results retained. This diagnostic changes interpretation only.',fontsize=10,transform=ax.transAxes)
    pdf.savefig(fig);plt.close(fig);pages+=1
    for path in paths.itertuples():
        z=tr[(tr.path==path.path_id)&(tr.scale=='raw')];w=win[win.path==path.path_id];cent=(w.start+w.end)/2
        fig,axs=plt.subplots(2,3,figsize=(11,7))
        for ax,name in zip(axs.flat,cfg['programs']):
            g=z[z.variable=='program:'+name];ax.plot(g.DPT,g.value,color='#4477AA');ax.set(title=name,xlabel='Raw DPT',ylabel='Frozen midrank score' if cfg['programs'][name]['method']=='reuse_frozen_score' else 'Mean ln(1+CP10K)')
        fig.suptitle(f'GSE314596 | primary k15/root2 | {path.nodes}\nSix RNA programs | saved LOESS span .5; no refit',fontsize=12)
        fig.text(.04,.02,f'Same-RNA description, not Tpex identity. Largest-DPT cells are C{po.loc[path.path_id,"max_DPT_state"]}; not necessarily the named endpoint.',fontsize=9)
        fig.tight_layout(rect=[0,.05,1,.92]);pdf.savefig(fig);plt.close(fig);pages+=1
        fig,axs=plt.subplots(3,2,figsize=(11,9))
        for ax,col in zip(axs.flat,cfg['protein_columns']):
            name=col.removeprefix('ADT_CLR_');g=z[z.variable=='protein:'+name];ax.plot(g.DPT,g.value,color='#228833');ax.set(title=name,xlabel='Raw DPT',ylabel='Existing non-isotype CLR')
        for group,color in [('A','#AA3377'),('B','#4477AA')]:axs[2,0].plot(cent,w[group+'_fraction'],label=group,color=color)
        axs[2,0].set(xlabel='Window center on raw DPT',ylabel='Fraction of all window cells',ylim=(-.02,1.02));axs[2,0].legend()
        axs[2,1].plot(cent,w.n,color='#555');axs[2,1].set(xlabel='Window center on raw DPT',ylabel='Window cells n')
        tiny=(w.n>0)&(w.n<10);axs[2,1].scatter(cent[tiny],w.n[tiny],color='#CC3311',s=12,label='n<10');axs[2,1].legend()
        fig.suptitle(f'GSE314596 | primary k15/root2 | {path.nodes}\nFour ADT overlays and actual window denominators',fontsize=12)
        fig.text(.04,.015,f'Display-only proteins. Largest-DPT cells: C{po.loc[path.path_id,"max_DPT_state"]}. Empty windows stay NA; tiny fractions are descriptive.',fontsize=9)
        fig.tight_layout(rect=[0,.04,1,.92]);pdf.savefig(fig);plt.close(fig);pages+=1
put(W/'receipts/compact_readout_v2.json',dict(status='PASS',pages=pages,source='saved tables only',new_model_fits=0))
progress('生成紧凑主组合读图册：'+str(pages)+'页，仅重绘保存值。');print('READOUT_PAGES',pages)
