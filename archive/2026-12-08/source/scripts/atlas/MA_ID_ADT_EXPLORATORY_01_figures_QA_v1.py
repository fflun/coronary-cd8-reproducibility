"""Descriptive interpretation overlay, final figure exports, independent checks."""
import json,math,statistics,itertools
from collections import defaultdict,Counter
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from MA_ID_ADT_EXPLORATORY_01_prepare_v1 import ROOT,RUN,read,write,tr,sha
T=RUN/'tables';F=RUN/'figures';checks=[]
def ck(n,v):checks.append(dict(check=n,passed=bool(v)));assert v,n
def number(x):return None if x in ['NA','','None'] else float(x)
roles=read(T/'cell_role_prelock.csv');rm={r['cell_key']:r for r in roles};vv=read(T/'cell_protein_values.csv');vi={(r['cell_key'],r['marker']):r for r in vv}
comparisons=read(T/'same_pool_comparisons.csv');members=read(T/'comparison_membership.csv');mi=defaultdict(lambda:defaultdict(list))
for r in members:mi[(r['cohort'],r['pool'],r['library'],r['mode'],r['comparison'])][r['role']].append(r['cell_key'])
for k,d in mi.items():
    ck('disjoint '+str(k),not set(d['target'])&set(d['reference']))
    for role,keys in d.items():
        ck('unique '+str(k)+role,len(keys)==len(set(keys)))
        ck('entry-free samepool '+str(k)+role,all(tr(rm[c]['entry_conflict']) is False and rm[c]['registered_unit']==k[1] and rm[c]['cohort']==k[0] and (rm[c]['library']==k[2] or k[3]=='SAME_POOL_LANE_MERGED_DESCRIPTIVE') for c in keys))
for r in comparisons:
    key=tuple(r[k] for k in ['cohort','pool','library','mode','comparison']);d=mi[key]
    xs=[number(vi[(c,r['marker'])][r['scale']]) for c in d['target']];ys=[number(vi[(c,r['marker'])][r['scale']]) for c in d['reference']];xs=[x for x in xs if x is not None];ys=[y for y in ys if y is not None]
    expected=statistics.median(xs)-statistics.median(ys) if xs and ys else None;actual=number(r['median_difference'])
    ck('independent medians '+str(key)+r['marker']+r['scale'],actual is None if expected is None else actual is not None and abs(actual-expected)<1e-11)
for r in read(T/'cell_reference_empirical_ranks.csv'):
    n=int(r['n_reference_measured']);val=number(r['empirical_midrank_fraction']);ck('rank bounds sparseNA',val is None if n<2 else val is not None and 0<=val<=1)
for r in read(T/'joint2_reference_membership.csv'):
    ck('case no self exact pool',r['case_cell_key']!=r['reference_cell_key'] and rm[r['case_cell_key']]['registered_unit']==rm[r['reference_cell_key']]['registered_unit'] and tr(rm[r['reference_cell_key']]['entry_conflict']) is False)
for c in roles:
    for marker in ['CD279','CD62L','CD127']:
        v=vi[(c['cell_key'],marker)];ck('core measured',v['measurement_status'].startswith('MEASURED'))
    ck('F7 TCRgd is NA',vi[(c['cell_key'],'TCRgd')]['measurement_status']=='NOT_MEASURED' if c['library']=='F7' else vi[(c['cell_key'],'TCRgd')]['measurement_status'].startswith('MEASURED'))
ck('target106 nested2',sum(tr(r['target']) is True for r in roles)==106 and sum(tr(r['joint_flag']) is True for r in roles)==2)
# Interpretive ledger retains computed numbers and does not change any cell label.
grades=read(T/'evidence_grade_target_readiness.csv');annotated=[]
for r in grades:
    final=r['evidence_grade'];note='No additional identity discrimination certified; individual continuous differences remain available and are not protein-negative results.'
    if r['pool']=='Slenders_pool_Hashtag3' and r['comparison'] in ['L2_vs_N','L2_vs_M']:
        subset=[v for v in comparisons if v['pool']==r['pool'] and v['comparison']==r['comparison'] and v['marker'] in ['CD279','CD62L','CD127']]
        ck('local compatible note supported all scales',len(subset)==9 and all(number(v['median_difference'])>0 for v in subset))
        final='DESCRIPTIVE_MEMORY_PLUS_CHECKPOINT_COMPATIBLE';note='Two L2 cells only; CD62L/CD127/CD279 median differences positive versus same-pool N or M on count/log1p/CLR. CD279 target median count0.5; no high cutoff, background correction or identity discrimination. A remains a competing explanation; not replicated.'
    annotated.append(dict(**r,final_descriptive_evidence_grade=final,interpretive_note=note,interpretation_type='post-computation qualitative task-section7 interpretation; not a new classifier or threshold'))
write(T/'evidence_grade_interpretive_overlay.csv',annotated)
write(T/'chart_contract.csv',[dict(figure='protein_combination_heatmap.png',question='How do three core protein differences vary across frozen same-pool comparisons?',family='heatmap',grain='pool-library-comparison; panelsCD279/CD62L/CD127',renderer='static Matplotlib',palette='blue-orange diverging plus NA grey',source='same_pool_comparisons.csv',scope='all same-library comparisons; exact n; no p values'),dict(figure='joint2_case_panel.png',question='Where are the two nested cases relative to same-pool nonexclusive RNA references?',family='raw dots and median',grain='cell within same pool;2casesx3markers',renderer='static Matplotlib',palette='blue focal diamond; neutral reference dots',source='joint2_case and reference membership plus cell values',scope='raw counts shown log1p; no CI or inferential stars; seed20260908 jitter')])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
keys=sorted({(r['cohort'],r['pool'],r['library'],r['comparison']) for r in comparisons if r['mode']=='SAME_POOL_SAME_LIBRARY'},key=lambda k:(k[0],int(k[1].split('Hashtag')[1]),k[2],k[3]))
markers=['CD279','CD62L','CD127'];mat=np.full((len(keys),3),np.nan);labels=[]
for i,k in enumerate(keys):
    for j,m in enumerate(markers):
        r=next(r for r in comparisons if (r['cohort'],r['pool'],r['library'],r['comparison'])==k and r['marker']==m and r['scale']=='CLR');v=number(r['median_difference']);mat[i,j]=np.nan if v is None else v
    labels.append(('Lav' if k[0].startswith('Lav') else 'Sle')+' H'+k[1].split('Hashtag')[1]+' '+k[2]+' '+k[3].replace('L2_vs_','vs ')+'  '+r['n_target']+'/'+r['n_reference'])
# Split two cohorts into columns so all93 comparisons remain legible.
fig,axes=plt.subplots(1,2,figsize=(14,18),gridspec_kw={'width_ratios':[1,1]});cmap=LinearSegmentedColormap.from_list('blueorange',['#D18C35','#FAFAFA','#287AA3']);cmap.set_bad('#D8D8D8');limit=float(np.nanmax(np.abs(mat)))
for ax,prefix in zip(axes,['Lav','Sle']):
    ix=[i for i,l in enumerate(labels) if l.startswith(prefix)];im=ax.imshow(mat[ix],cmap=cmap,vmin=-limit,vmax=limit,aspect='auto');ax.set_yticks(range(len(ix)),[labels[i] for i in ix],fontsize=8);ax.set_xticks(range(3),markers);ax.xaxis.tick_top();ax.set_title(('GSE251907 | G3/G4 kept separate' if prefix=='Lav' else 'GSE182950 | F7'),pad=28)
    for a,i in enumerate(ix):
        for j in range(3):ax.text(j,a,'NA' if np.isnan(mat[i,j]) else f'{mat[i,j]:+.2f}',ha='center',va='center',fontsize=7,color='#222222')
fig.suptitle('Exploratory same-pool protein combination differences | v1',fontsize=15,y=.994)
fig.text(.5,.977,'CLR median(target) - median(reference); row label n=L2/reference. Grey=not evaluable; no cell-level inference.',ha='center',fontsize=10)
fig.subplots_adjust(left=.19,right=.92,top=.944,bottom=.06,wspace=.85);cax=fig.add_axes([.94,.2,.015,.55]);fig.colorbar(im,cax=cax,label='CLR median difference')
fig.text(.5,.025,'Primary106; original315/15/13 membership unchanged. Source units are not independent mice. Raw/log1p and lane sensitivities accompany this figure.',ha='center',fontsize=8)
fig.savefig(F/'protein_combination_heatmap.png',dpi=150);plt.close(fig)
jm=read(T/'joint2_reference_membership.csv');jkeys=sorted({r['case_cell_key'] for r in jm});rng=np.random.default_rng(20260908);fig,axes=plt.subplots(2,3,figsize=(13,8),sharey=False)
for i,jkey in enumerate(jkeys):
    for j,m in enumerate(markers):
        ax=axes[i,j];groups=[('case',[jkey])]+[(v,[r['reference_cell_key'] for r in jm if r['case_cell_key']==jkey and r['comparison']=='joint_vs_'+v]) for v in ['N','M','A','nonjoint_L2']]
        ticks=[]
        for x,(label,ids) in enumerate(groups):
            y=[number(vi[(k,m)]['log1p']) for k in ids];y=[v for v in y if v is not None];ticks.append(label.replace('nonjoint_','')+'\nn='+str(len(y)))
            if y:
                ax.scatter(x+rng.uniform(-.13,.13,len(y)),y,s=45 if x==0 else 15,marker='D' if x==0 else 'o',c='#287AA3' if x==0 else '#999999',alpha=1 if x==0 else .6);ax.plot([x-.23,x+.23],[statistics.median(y)]*2,color='#222222',linewidth=1.4)
        ax.set_xticks(range(5),ticks);ax.set_ylabel('log1p(raw ADT count)');ax.set_title(rm[jkey]['registered_unit'].replace('Slenders_pool_','Slenders ')+' | '+m);ax.grid(axis='y',color='#EEEEEE')
fig.suptitle('Exploratory nested joint cases | GSE182950 F7 | v1',fontsize=15);fig.text(.5,.925,'Two single-cell cases within106, not independent replication. N/M/A references overlap; other L2 allowed; new entry conflicts excluded.',ha='center',fontsize=9)
fig.tight_layout(rect=[0,.05,1,.9]);fig.text(.5,.018,'Blue diamond=case; grey dots=reference cells; black line=median. No calibrated antibody background, CI, bootstrap or p values.',ha='center',fontsize=9);fig.savefig(F/'joint2_case_panel.png',dpi=160);plt.close(fig)
write(T/'independent_QA.csv',checks)
print(json.dumps(dict(checks=len(checks),passed=all(r['passed'] for r in checks),figures=2,descriptive_local_clue_rows=sum(r['final_descriptive_evidence_grade']=='DESCRIPTIVE_MEMORY_PLUS_CHECKPOINT_COMPATIBLE' for r in annotated))))
