"""Six preregistered static figure groups, read-only result tables, no new analysis."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
R=Path(__file__).resolve().parents[2];O=R/'results/MA_R2_v1/run01';T=O/'tables';F=O/'figures'
def read(n):return pd.read_csv(T/(n+'.csv'))
co=['Wang2023','Lavillegrand2024','Slenders2022','Cochain2018','Winkels2018']
short=['Wang','Lavillegrand','Slenders','Cochain','Winkels']
colors=['#406B96','#BD8532','#BE6C3C','#7F853E','#AD6685'];marks=['o','s','^','D','v']
cm=LinearSegmentedColormap.from_list('signed',['#BD8532','#FAFAFA','#406B96']);cm.set_bad('#D7D7D7')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':300})
contract=[]
def save(fig,name,title,note,source):
    fig.suptitle(title,fontsize=17,y=.995);fig.text(.5,.93 if fig.get_figheight()<10 else .965,note,ha='center',fontsize=10)
    fig.savefig(F/(name+'.png'),dpi=300,bbox_inches='tight');plt.close(fig)
    contract.append(dict(figure=name+'.png',question=title,source=source,grain=note,palette='blue/gold signed; five explicit roots plus shapes for cohort',surface='300dpi static PNG per frozen task',QA='inspect exported PNG; NA never zero'))
u=read('unit_split_coherence');u=u[u.view=='PRIMARY1757'];cs=read('cohort_split_summary');cs=cs[(cs.view=='PRIMARY1757')&(cs.metric=='rho_depth')];ps=list(read('program_consistency_class').program.unique())
fig,axs=plt.subplots(5,2,figsize=(15,19));fig.subplots_adjust(top=.93,hspace=.6,wspace=.25)
for ax,p in zip(axs.flat,ps):
    for j,c in enumerate(co):
        z=u[(u.test==p)&(u.cohort==c)].rho_depth.dropna().to_numpy();jitter=np.linspace(-.12,.12,len(z)) if len(z)>1 else np.zeros(len(z))
        ax.scatter(j+jitter,z,color=colors[j],marker=marks[j],s=24,alpha=.7)
        if len(z):ax.scatter(j,np.median(z),s=80,marker='_',color='black',zorder=4)
        ax.text(j,-1.2,f'n={len(z)}',ha='center',fontsize=8)
    ax.set_title(p);ax.set_xticks(range(5),short,rotation=20);ax.set_xlim(-.4,4.4);ax.set_ylim(-1.3,1.05);ax.axhline(0,color='#AAA',lw=.6);ax.set_ylabel('Depth-adjusted rho')
save(fig,'01_split_unit_cohort','MA-R2 | split-half program coherence','Points = registered units; black marks = medians (n=1 descriptive only); not independent mice','unit_split_coherence.csv;cohort_split_summary.csv')
fig,axs=plt.subplots(5,2,figsize=(13,20));fig.subplots_adjust(top=.93,hspace=.55,wspace=.3)
for ax,p in zip(axs.flat,ps):
    z=u[u.test==p].dropna(subset=['rho_raw','rho_depth'])
    for j,c in enumerate(co):
        sub=z[z.cohort==c];ax.scatter(sub.rho_raw,sub.rho_depth,s=30,color=colors[j],marker=marks[j],label=short[j])
    ax.plot([-1,1],[-1,1],ls='--',color='#888',lw=.8);ax.axhline(0,color='#CCC',lw=.5);ax.axvline(0,color='#CCC',lw=.5)
    ax.set(xlim=(-1.05,1.05),ylim=(-1.05,1.05),xlabel='Raw Spearman rho',ylabel='Depth-adjusted rank rho',title=p+f' | n={len(z)} units')
    if len(z)==0:ax.text(0,0,'NOT EVALUABLE',ha='center',color='#555')
axs[0,0].legend(fontsize=7,loc='lower right')
save(fig,'02_raw_depth','MA-R2 | raw and depth-adjusted association','Same units on both axes; diagonal = unchanged; sparse panels remain sparse, not biological negatives','unit_split_coherence.csv')
cs2=read('cohort_axis_summary');cs2=cs2[(cs2.view=='PRIMARY1757')&(cs2.kind=='axis_pair')];pairs=list(cs2.test.unique())
def heat(ax,tab,tests,columns,metric,title,label_col='cohort',value_col='median',n_col='n_evaluable_units',min_n=2):
    values=np.full((len(tests),len(columns)),np.nan);notes={}
    for i,p in enumerate(tests):
        for j,c in enumerate(columns):
            z=tab[(tab.test==p)&(tab[label_col]==c)&(tab.metric==metric)]
            if len(z):
                r=z.iloc[0];n=int(r[n_col]);v=r[value_col];values[i,j]=v if n>=min_n else np.nan
                notes[i,j]=f'{v:+.2f}\nn={n}' if n>=min_n and np.isfinite(v) else f'NA\nn={n}'
            else:notes[i,j]='NA'
    im=ax.imshow(values,cmap=cm,vmin=-1,vmax=1,aspect='auto')
    for (i,j),s in notes.items():ax.text(j,i,s,ha='center',va='center',fontsize=8)
    ax.set_xticks(range(len(columns)),columns,rotation=25,ha='right');ax.set_yticks(range(len(tests)),[x.replace('__',' /\n') for x in tests]);ax.set_title(title);return im
fig,axs=plt.subplots(1,2,figsize=(20,10));fig.subplots_adjust(top=.9,wspace=.75,bottom=.15,left=.19)
for ax,metric in zip(axs,['rho_raw','rho_depth']):im=heat(ax,cs2,pairs,co,metric,metric)
fig.colorbar(im,ax=axs,shrink=.55,label='Equal-unit median rho')
save(fig,'03_competing_axes','MA-R2 | nine fixed axis relationships','Each tile = cohort median of >=2 eligible registered units; grey = NA; shared memory/naive genes remain flagged','cohort_axis_summary.csv')
sen=read('prespecified_sensitivity');sen=sen[(sen.kind=='split')&(sen.metric=='rho_depth')];ts=read('Wang_tissue_summary');ts=ts[(ts.kind=='split')&(ts.metric=='rho_depth')]
fig,axs=plt.subplots(1,2,figsize=(17,10));fig.subplots_adjust(top=.9,left=.17,wspace=.5,bottom=.17)
im=heat(axs[0],sen,ps,['PRIMARY1757','EXCLUDE70','NON_WANG','LEAVE_LARGEST_N_UNIT'],'rho_depth','Predefined views',label_col='view',value_col='equal_cohort_median',n_col='n_evaluable_cohorts',min_n=1)
heat(axs[1],ts,ps,['ATLO','PLAQUE'],'rho_depth','Wang tissue description')
axs[0].set_xlabel('n = eligible cohorts; n=1 descriptive only');axs[1].set_xlabel('n = eligible registered units; n<2 shown NA')
save(fig,'04_prespecified_sensitivity','MA-R2 | fixed sensitivity descriptions','No tissue effect test, threshold search or flag redefinition; removal uses largest n_CD8 unit, not joint flags','prespecified_sensitivity.csv;Wang_tissue_summary.csv')
ld=read('LODO_source_consistency');tests=list(ld.test.unique());fig,axs=plt.subplots(1,2,figsize=(20,17));fig.subplots_adjust(top=.92,left=.2,bottom=.11,wspace=.65)
for ax,metric in zip(axs,['rho_raw','rho_depth']):
    z=ld[ld.metric==metric];mat=np.full((len(tests),5),np.nan)
    for i,p in enumerate(tests):
        for j,c in enumerate(co):
            r=z[(z.test==p)&(z.held_out_cohort==c)].iloc[0];valid=r.status!='NOT_EVALUABLE'
            if valid:mat[i,j]=1 if r.direction_agrees else -1
            note=('same' if r.direction_agrees else 'diff') if valid else 'NA'
            ax.text(j,i,note+f'\n{r.n_reference_cohorts}C/{r.n_test_units}U',ha='center',va='center',fontsize=7)
    ax.imshow(mat,cmap=cm,vmin=-1,vmax=1,aspect='auto');ax.set_xticks(range(5),short,rotation=25,ha='right');ax.set_yticks(range(len(tests)),[x.replace('__',' /\n') for x in tests],fontsize=9);ax.set_title(metric)
save(fig,'05_LODO_directions','MA-R2 | retrospective held-out source directions','Blue = same sign; gold = different; grey = not evaluable. C = reference cohorts; U = held-out eligible units. NOT external validation','LODO_source_consistency.csv')
fig,ax=plt.subplots(figsize=(13,7));fig.subplots_adjust(top=.84,left=.04,right=.98,bottom=.07);ax.axis('off')
data=[['Selection-associated','S1 flags only','13 = 10 unresolved + 3 boundary'],['Gene-disjoint, same cells','Internal coherence','Shared depth / source; not identity'],['Source-held-out retrospective','Internal source diagnostic','All cohorts already observed in S1'],['Truly external','NONE','No new unseen cohort'],['Protein / function','NOT ESTABLISHED','Not authorized in MA-R2'],['Target readiness','NOT READY','No membership or identity upgrade']]
table=ax.table(cellText=data,colLabels=['Evidence level','Current status','Interpretation boundary'],cellLoc='left',colLoc='left',colWidths=[.31,.28,.41],loc='center');table.auto_set_font_size(False);table.set_fontsize(11);table.scale(1,2.6)
for (i,j),cell in table.get_celld().items():cell.set_edgecolor('#DDD');cell.set_facecolor('#E6EEF5' if i==0 else '#FFFFFF')
save(fig,'06_evidence_levels','MA-R2 | evidence levels and target readiness','Program coordination is distinct from biological replication and target identity; frozen1757 and13flags unchanged','evidence_independence.csv;target_readiness.csv')
pd.DataFrame(contract).to_csv(O/'report/figure_contract.csv',index=False)
print('Six frozen figure groups exported; no analysis recalculation')
