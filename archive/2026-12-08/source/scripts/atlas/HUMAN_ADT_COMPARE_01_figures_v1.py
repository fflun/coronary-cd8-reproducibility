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
z=pd.read_csv(TAB/'same_cell_combination_values.csv');trace=pd.read_csv(TAB/'reference_trace.csv');e=pd.read_csv(TAB/'candidate_marker_effects.csv');s=pd.read_csv(TAB/'cohort_summary.csv');u=pd.read_csv(TAB/'unit_effects.csv');loo=pd.read_csv(TAB/'leave_one_unit_out.csv')
p99=set(pd.read_csv(TAB/'P99_membership.csv').barcode);full=pd.read_csv(TAB/'full101_distribution_membership.csv');records=[]
wide={k:g.pivot(index='barcode',columns='source_feature',values='value') for k,g in z.groupby('layer_kind')}
def save(fig,name,cls,scope):
    p=FIG/(name+'.png');assert not p.exists();fig.savefig(p,dpi=160,bbox_inches='tight');plt.close(fig);records.append(dict(path=p.relative_to(ROOT).as_posix(),figure_class=cls,scope=scope,source='GSE314596; original ADT CSV; HUMAN-ADT-COMPARE-01 v1',visual_QA='PENDING'))
groups={'C':sorted(p99)}
for cmp in ['P','N','M','A']:groups[cmp]=sorted(set(trace.loc[trace.comparison==cmp,'reference_barcode']))
for layer in ['data','counts']:
    fig,axs=plt.subplots(4,5,figsize=(16,13));scale='original CLR margin2' if layer=='data' else 'original counts (untransformed)'
    for ax,f in zip(axs.flat,F):
        vals=[wide[layer].loc[g,f].dropna().to_numpy() for g in groups.values()]
        bp=ax.boxplot(vals,tick_labels=list(groups),whis=(0,100),showfliers=False,patch_artist=True,widths=.6)
        for patch,c in zip(bp['boxes'],['#e09242','#70899a','#9ab2a0','#b8b3a7','#c2a4b1']):patch.set_facecolor(c)
        ax.set_title(f);ax.set_ylabel(scale,fontsize=8);ax.grid(axis='y',alpha=.15)
    axs.flat[-1].axis('off');axs.flat[-1].text(0,1,'C: P99 candidates, n=99\nP: original refs, n=422\nN: low-context naive/Tcm proxy, n=335\nM: GZMK-transition proxy, n=1299\nA: activation/HLA-II/stress proxy, n=3943\n\nBoxes: pooled-cell median/IQR\nWhiskers: observed full range\nNot unit-weighted effects; no tests\nN effect uses 98 candidates / 18 units',va='top',fontsize=10)
    fig.suptitle(f'Observed protein distributions | {scale}\nGSE314596; C/P/M/A: 19 working units, N:18; v1; no positivity gates',fontsize=15,y=1.015);fig.tight_layout();save(fig,'01_distributions_'+layer,'observed_distribution','P99 and each fixed eligible reference pool; counts and CLR separate')
fig,axs=plt.subplots(2,2,figsize=(17,15));maximum=float(u.loc[u.view=='main','unit_effect'].abs().max());cmap=plt.get_cmap('PuOr_r').copy();cmap.set_bad('#dddddd')
for ax,cmp in zip(axs.flat,['P','N','M','A']):
    g=u[(u.view=='main')&(u.comparison==cmp)];mat=g.pivot(index='unit_id',columns='marker',values='unit_effect').reindex(columns=F)
    im=ax.imshow(np.ma.masked_invalid(mat.to_numpy()),aspect='auto',cmap=cmap,vmin=-maximum,vmax=maximum)
    ax.set_xticks(range(19),F,rotation=65,ha='right',fontsize=8);ax.set_yticks(range(len(mat)),mat.index,fontsize=9)
    a=s[(s.view=='main')&(s.comparison==cmp)].iloc[0];ax.set_title(f'{cmp}: C{a.candidate_n} / R{a.reference_n} / U{a.units_n}; grey=NA')
fig.suptitle('Within-working-unit candidate minus reference CLR medians\nGSE314596; candidate once, then unit median; same colour scale; v1',fontsize=15);fig.tight_layout(rect=[0,0,.94,.94]);cax=fig.add_axes([.955,.22,.015,.5]);fig.colorbar(im,cax=cax,label='Unit median difference (CLR)');save(fig,'02_unit_differences','unit_difference','All 19 markers, all 19 P99 units; N sample35 explicit NA')
combos=[('CD45RA','CD45RO'),('CCR7.1','SELL.1'),('PDCD1.1','TNFRSF9.1'),('PDCD1.1','SLAMF6.1'),('CD8A.1','CD4.1')]
for cmp in ['P','N','M','A','full101']:
    fig,axs=plt.subplots(2,3,figsize=(14,9));w=wide['data']
    if cmp=='full101':cs=sorted(p99);rs=[];extra=sorted(set(full.barcode)-p99);title='Full101 descriptive context: P99 circles + 2 nonprimary cases (x); 20 units'
    else:
        tr=trace[trace.comparison==cmp];cs=sorted(set(tr.barcode));rs=sorted(set(tr.reference_barcode));extra=[];a=s[(s.view=='main')&(s.comparison==cmp)].iloc[0];title=f'{cmp}: C{len(cs)} / R{len(rs)} / U{a.units_n}; eligible comparator'
    for ax,(xf,yf) in zip(axs.flat,combos):
        if rs:ax.scatter(w.loc[rs,xf],w.loc[rs,yf],s=9,c='#999999',alpha=.3,label=f'{cmp} reference',rasterized=True)
        if (xf,yf)==('PDCD1.1','SLAMF6.1'):
            sc=ax.scatter(w.loc[cs,xf],w.loc[cs,yf],s=25,c=w.loc[cs,'HAVCR2.1'],cmap='viridis',vmin=0,vmax=float(w.HAVCR2_1.max()) if 'HAVCR2_1' in w else float(w['HAVCR2.1'].max()),edgecolors='#5c3820',linewidths=.4,label='Candidate')
            fig.colorbar(sc,ax=ax,label='Candidate HAVCR2.1 CLR',fraction=.045)
        else:ax.scatter(w.loc[cs,xf],w.loc[cs,yf],s=23,c='#ce7b27',edgecolors='white',linewidths=.3,label='Candidate')
        if extra:ax.scatter(w.loc[extra,xf],w.loc[extra,yf],s=55,c='#54738f',marker='x',linewidths=1.5,label='2 context-only cases')
        ax.set_xlabel(xf+' (CLR)');ax.set_ylabel(yf+' (CLR)');ax.grid(alpha=.12)
    axs.flat[-1].axis('off');axs.flat[-1].text(0,1,title+'\n\nEvery point is one barcode.\nNo quadrants / thresholds / new labels.\nShared memory proteins do not certify identity.\nCheckpoint proteins can reflect activation.\nHAVCR2 colour is continuous, not positive/negative.\n\nFull101 extra cases never enter P99 effects.\nWorking units are not verified donors.',va='top',wrap=True,fontsize=10)
    axs.flat[0].legend(fontsize=8,frameon=False);fig.suptitle('Same-cell continuous protein combinations | '+cmp+'\nGSE314596; existing ADT CLR margin2; v1',fontsize=15);fig.tight_layout(rect=[0,0,1,.94]);save(fig,'03_same_cell_'+cmp,'same_cell_combination',title)
order=[('main','P'),('full5','P'),('main','N'),('same_cluster','N'),('main','M'),('same_cluster','M'),('main','A'),('same_cluster','A')]
fig,ax=plt.subplots(figsize=(15,10));matrix=np.array([[float(s[(s.view==v)&(s.comparison==c)&(s.marker==f)]['median'].iloc[0]) for v,c in order] for f in F]);cm=ListedColormap(['#4b6c8b','#ededed','#c7823b']);norm=BoundaryNorm([-1.5,-.5,.5,1.5],3);ax.imshow(np.sign(matrix),cmap=cm,norm=norm,aspect='auto')
for i,f in enumerate(F):
    for j,(v,c) in enumerate(order):
        l=loo[(loo.view==v)&(loo.comparison==c)&(loo.marker==f)];n=int(l.direction_changed.eq(True).sum());ax.text(j,i,f'{matrix[i,j]:+.3f}\nLOO {n}/{len(l)}',ha='center',va='center',fontsize=8)
labels=[]
for v,c in order:
    a=s[(s.view==v)&(s.comparison==c)].iloc[0];labels.append(f'{v}\n{c}: C{a.candidate_n}/R{a.reference_n}/U{a.units_n}')
ax.set_xticks(range(8),labels,fontsize=8);ax.set_yticks(range(19),F);ax.set_title('Reference / predefined sensitivity directions (not evidence scores)\nGSE314596; equal-unit CLR median; blue <0, grey =0, orange >0; LOO = direction-change count; v1',pad=18);fig.tight_layout();save(fig,'04_reference_sensitivity','reference_sensitivity','All 8 views; same-cluster N is single candidate/unit CASE_ONLY')
with (OUT/'logs/figure_inventory.json').open('x') as f:json.dump(records,f,indent=2)
print(json.dumps(dict(figures=len(records),classes=len(set(a['figure_class'] for a in records)),status='RENDERED_VISUAL_QA_PENDING')))
