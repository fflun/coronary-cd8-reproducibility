"""Fixed three chart families and answer-first descriptive companion; synthetic CLI only."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
AXES=['definition_depleted_HALLMARK_APOPTOSIS','definition_depleted_HALLMARK_GLYCOLYSIS','definition_depleted_HALLMARK_OXIDATIVE_PHOSPHORYLATION','tissue_retention_associated']
LABELS=['Apoptosis\n(S-depleted)','Glycolysis\n(S-depleted)','OXPHOS\n(S-depleted)','Retention\n3 genes']
BLUE='#3D74B6';ORANGE='#D4873C';GRAY='#DADDE1'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#25313B'})
def render(run,synthetic=True,proportion_qa_revision=False):
    run=Path(run);tables=run/'tables';figures=run/'figures';prefix='SYNTHETIC_' if synthetic else ''
    heading='SYNTHETIC E2E-IR1 | engineering test only' if synthetic else 'HUMAN-CD8-BIOLOGY-01 | frozen candidate descriptive evidence'
    source='Synthetic fixtures; NOT human findings. Real 127 full / 126 primary task remains NOT EXECUTED.' if synthetic else 'Frozen127 full set for proportions; 126 primary for effects. Descriptive only; original units are not automatically donors.'
    exported=[]
    def finish(fig,name):
        fig.text(.02,.015,source,fontsize=9)
        path=figures/(prefix+name+'.png')
        if path.exists():raise FileExistsError(path)
        fig.savefig(path,dpi=150,bbox_inches='tight');plt.close(fig);exported.append(path)
    if synthetic:
        sp=pd.read_csv(tables/'synthetic_proportions.csv')
    else:
        sp=pd.read_csv(tables/'candidate_proportion_by_sample.csv').rename(columns={'n_candidate127':'candidate_n','n_cd8':'CD8_n','sample_id':'unit_id','candidate_CD8_proportion':'proportion'})
    datasets=list(sp.dataset.unique());fig,axs=plt.subplots(1,len(datasets),figsize=(17,8),squeeze=False)
    for ax,ds in zip(axs[0],datasets):
        z=sp[sp.dataset==ds].reset_index(drop=True);yy=np.arange(len(z));valid=z.proportion.notna()
        ax.scatter(z.loc[valid,'proportion']*100,yy[valid],color=BLUE,s=38)
        for i,r in z.iterrows():
            if pd.isna(r.proportion):ax.text(-7,i,'NA',ha='center',va='center',color='#59616B')
        ax.set_yticks(yy,[f'{r.unit_id} [{r.unit_type}] {r.candidate_n}/{r.CD8_n}' for r in z.itertuples()]);ax.set_ylim(len(z)-.5,-.5)
        ax.set_xlim(-10,max(55,float(z.proportion.max()*100)+5 if valid.any() else 55));ax.set_xticks([0,25,50,75,100] if valid.any() and z.proportion.max()>.5 else [0,25,50]);ax.axvline(0,color='#A0A5AB',lw=.6)
        ax.set_title(ds);ax.set_xlabel('Candidate / CD8 (%)');ax.grid(axis='x',color='#EEEEEE');ax.set_axisbelow(True)
    fig.suptitle(heading+'\nCandidate / CD8 by registered unit; NA is not zero',fontsize=14);fig.tight_layout(rect=[0,.05,1,.9]);finish(fig,'proportions_qa2' if proportion_qa_revision else 'proportions')
    if proportion_qa_revision:return exported
    units=pd.read_csv(tables/'all_unit_effects.csv');z=units[(units.view=='primary')&units.contrast.isin(['N','M','A'])&units.feature.isin(AXES)].copy()
    order=list(dict.fromkeys(zip(z.dataset,z.unit_id,z.unit_level)))
    columns=[(c,a) for c in ['N','M','A'] for a in AXES]
    m=np.full((len(order),len(columns)),np.nan)
    for i,(ds,u,level) in enumerate(order):
        for j,(c,a) in enumerate(columns):
            row=z[(z.dataset==ds)&(z.unit_id==u)&(z.contrast==c)&(z.feature==a)]
            if len(row)==1:m[i,j]=row.effect.iloc[0]
    cmap=LinearSegmentedColormap.from_list('blue_white_orange',[BLUE,'#FFFFFF',ORANGE]);cmap.set_bad(GRAY)
    fig,ax=plt.subplots(figsize=(17,max(7,len(order)*.38)));im=ax.imshow(np.ma.masked_invalid(m),vmin=-.6,vmax=.6,cmap=cmap,aspect='auto')
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):ax.text(j,i,'NA' if np.isnan(m[i,j]) else f'{m[i,j]:+.2f}',ha='center',va='center',fontsize=8)
    ax.set_yticks(range(len(order)),[f'{ds} / {u} [{level}]' for ds,u,level in order]);ax.set_xticks(range(12),[c+'\n'+LABELS[AXES.index(a)] for c,a in columns],fontsize=9)
    fig.colorbar(im,ax=ax,label='Within-cohort mean rank-score difference (candidate - reference)',shrink=.7)
    ax.set_title(heading+'\nN naive/Tcm; M GZMK memory proxy; A activation/stress boundary | same-RNA only',pad=16)
    fig.tight_layout(rect=[0,.06,1,1]);finish(fig,'unit_effects')
    summary=pd.read_csv(tables/'cohort_direction_summary.csv');views=['primary','exclude_6_balance_strata','GSE314596_scrublet_le_0_2','exclude_sample20','exclude_sample22','same_cluster']
    rows=list(dict.fromkeys(zip(summary.dataset,summary.contrast)));fig,axs=plt.subplots(2,2,figsize=(18,13))
    for ax,feature,label in zip(axs.flat,AXES,LABELS):
        mat=np.full((len(rows),len(views)),np.nan);text={}
        for i,(ds,c) in enumerate(rows):
            for j,v in enumerate(views):
                a=summary[(summary.dataset==ds)&(summary.contrast==c)&(summary.view==v)&(summary.feature==feature)]
                if len(a)==0:text[i,j]='N/A'
                elif not bool(a.applicable.iloc[0]):text[i,j]='N/A'
                else:
                    value=a.median_effect.iloc[0];mat[i,j]=value;text[i,j]='NA' if pd.isna(value) else f'{value:+.2f}'
        ax.imshow(np.ma.masked_invalid(mat),vmin=-.6,vmax=.6,cmap=cmap,aspect='auto')
        for (i,j),t in text.items():ax.text(j,i,t,ha='center',va='center',fontsize=8)
        ax.set_yticks(range(len(rows)),[d+' / '+c for d,c in rows],fontsize=9);ax.set_xticks(range(6),['Primary','6 failed\nstrata out','Scrublet','sample20\nout','sample22\nout','Same\ncluster'],fontsize=9);ax.set_title(label.replace('\n',' '))
    fig.suptitle(heading+'\nFixed-view median unit effects; N/A = out of scope, NA = applicable without measurement/coverage',fontsize=14)
    fig.tight_layout(rect=[0,.06,1,.93]);finish(fig,'sensitivity')
    claims=pd.read_csv(tables/'claim_evidence_table.csv')
    report=run/('SYNTHETIC_chain_report.md' if synthetic else 'descriptive_companion.md')
    lines=['# '+heading,'',source,'','Numerical chain is not evidence-package completion and is not Controller PASS.','',f'{len(claims)} contrast/cohort/feature records, not independent biological replications.','', 'Claim categories:']
    for key,n in claims.permitted_claim.value_counts().items():lines.append(f'- {key}: {n}')
    lines+=['','All new axes are same-RNA supplementary; CCR7/SELL/KLF2 remain selection-associated; depth is technical only. Pool and working-unit labels do not imply donor independence. NA, constant and inapplicable views are retained.','', 'LOO values remain in leave_one_unit_out.csv; no adaptive scenario or new statistical test.','', 'Figures:']+[f'- {p.relative_to(run).as_posix()}' for p in exported]
    with report.open('x',encoding='utf-8') as f:f.write('\n'.join(lines)+'\n')
    return exported+[report]
if __name__=='__main__':
    root=Path(__file__).resolve().parents[2];print('\n'.join(str(p) for p in render(root/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01',True)))
