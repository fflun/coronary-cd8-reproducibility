"""Independent arithmetic checks, existing-gene contribution joins, static figures and report."""
import json,hashlib,shutil,textwrap,sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parents[2]/'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE246315-FROZEN41-PROGRAM-REPLICATION-01'
RUN=ROOT/'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1'
ANA=RUN/'remote/analysis';OUT=RUN/'review';OUT.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text(encoding='utf-8'))
qc=[]
def ck(name,ok,detail=''):
    qc.append(dict(check=name,PASS=bool(ok),detail=str(detail)))
    pd.DataFrame(qc).to_csv(OUT/'independent_checks.csv',index=False)
    assert ok,(name,detail)
def bh(p):
    p=np.asarray(p,float);o=np.argsort(p);q=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];r=np.empty(len(p));r[o]=np.minimum(q,1);return r
def correlation(x,y,rank=False):
    if rank:x,y=pd.Series(x).rank(method='average'),pd.Series(y).rank(method='average')
    return np.corrcoef(np.asarray(x,float),np.asarray(y,float))[0,1]
def es(scores,genes):
    hit=np.array([x in genes for x in scores.index]);w=np.abs(scores.values)*hit
    a=np.cumsum(w/w.sum()-(~hit)/(~hit).sum());mx=max(a.max(),0);mn=min(a.min(),0)
    return mx if mx>-mn else mn
def write(df,name):
    df.to_csv(OUT/f'{name}.csv',index=False)
    shutil.copy2(OUT/f'{name}.csv',ROOT/f'results/tables/{TASK}_{name}_v1.csv')
def genes(x):return set() if pd.isna(x) or not str(x) else set(str(x).split(';'))
def fmt(x):return 'NA' if pd.isna(x) else f'{x:.4g}'
def md(df):
    return '|'+ '|'.join(df.columns)+'|\n|'+'|'.join(['---']*len(df.columns))+'|\n'+'\n'.join('|'+ '|'.join(str(x) for x in row)+'|' for row in df.itertuples(index=False,name=None))
cfg=load(RUN/'design_freeze.json');sets=load(RUN/'inputs/gene_sets41.json');branches=cfg['branches']
ck('analysis_exit',load(ANA/'exit.json')['exit']==0)
for x in cfg['protected_inputs']:
    p=ROOT/x['path'];ck('protected_'+x['staged'],sha(p)==x['sha256'] and p.stat().st_size==x['bytes'])
for x in cfg['staged']:
    p=RUN/'inputs'/x['path'];ck('staged_'+x['path'],sha(p)==x['sha256'])
disc=pd.read_csv(RUN/'inputs/discovery.csv').set_index('pathway');core=pd.read_csv(RUN/'inputs/core17.csv').pathway.tolist()
ck('core17_frozen_before_results',len(core)==17 and set(core)==set(disc.index[disc.FDR<.05]) and sha(RUN/'inputs/core17.csv')==cfg['core17_sha256'])
allres=pd.read_csv(ANA/'all_branches_all41.csv');corr=pd.read_csv(ANA/'NES_concordance.csv');coverage=pd.read_csv(RUN/'inputs/branch_coverage.csv')
ck('12x41',len(allres)==492 and set(allres.branch)==set(branches) and not allres.duplicated(['branch','pathway']).any())
parent=ROOT/'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01/remote_final/analysis'
audit=[]
for b in branches:
    d=allres[allres.branch==b].set_index('pathway');rank=pd.read_csv(ANA/b/'rank_input.csv');src=pd.read_csv(RUN/'inputs'/b/'fixed853_effects.csv');lib=pd.read_csv(RUN/'inputs'/b/'library_QC.csv');design=pd.read_csv(parent/b/'design_matrix.csv')
    ck(b+'_paired_direction',(design.library.values==lib.library.values).all() and np.array_equal(design.candidate_statuscandidate.values,lib.arm.eq('candidate').astype(int).values))
    ck(b+'_unchanged_rank',np.allclose(rank.set_index('source_feature_id').logFC,src.set_index('source_feature_id').loc[rank.source_feature_id,'logFC']) and set(rank.source_feature_id)==set(src.loc[src.estimable,'source_feature_id']))
    ck(b+'_BH_all',np.allclose(d.loc[d.eligible,'padj_all'],bh(d.loc[d.eligible,'pval']),atol=1e-12))
    j=d.eligible&d.core17
    ck(b+'_BH17',np.allclose(d.loc[j,'padj_discovery17'],bh(d.loc[j,'pval']),atol=1e-12) and d.loc[~j,'padj_discovery17'].isna().all())
    ck(b+'_NA',d.loc[~d.eligible,['NES','pval','padj_all']].isna().all().all())
    scores=rank.set_index('source_symbol').logFC
    for p,row in d.iterrows():
        n=len(set(scores.index)&set(sets[p]));ck(b+'_coverage_'+p,n==row['size'])
        if row.eligible:ck(b+'_ES_'+p,np.isclose(es(scores,set(sets[p])),row.ES,atol=1e-10))
        ck(b+'_family_'+p,bool(row.core17)==(p in core))
        if row.eligible:
            same=np.sign(row.NES)==np.sign(row.discovery_NES) if pd.notna(row.discovery_NES) else None
            q=row.padj_discovery17 if row.core17 else row.padj_all
            expected='DISCOVERY_NOT_EVALUABLE' if same is None else 'OPPOSITE_DIRECTION' if not same else ('PRIMARY_SUPPORT' if row.core17 else 'SUPPLEMENTARY_SUPPORT') if q<.05 else 'SAME_DIRECTION_EXPLORATORY' if q<.25 or row.pval<.05 else 'DIRECTION_ONLY'
        else:expected='NOT_EVALUABLE'
        ck(b+'_grade_'+p,row.evidence_grade==expected)
    for f in ['core17','all41']:
        q=d[d.NES.notna()&d.discovery_NES.notna()&((d.core17)|(f=='all41'))];v=corr[(corr.branch==b)&(corr.family==f)].iloc[0]
        ck(b+'_correlation_'+f,len(q)==v.n and np.isclose(correlation(q.NES,q.discovery_NES),v.pearson) and np.isclose(correlation(q.NES,q.discovery_NES,rank=True),v.spearman) and sum(np.sign(q.NES)==np.sign(q.discovery_NES))==v.same_n)
    audit.append(dict(branch=b,reason_counts=json.dumps(src.reason.value_counts().to_dict()),logFC_direction='candidate_minus_reference',input_genes=len(rank)))
write(allres,'all_branches_all41');write(corr,'NES_concordance');write(coverage,'branch_coverage');write(pd.DataFrame(audit),'input_reason_direction_audit')
p8=allres[allres.branch=='P8'].set_index('pathway');pairs=[];members=[]
for b in branches:
    rank=pd.read_csv(ANA/b/'rank_input.csv').set_index('source_symbol');d=allres[allres.branch==b].set_index('pathway')
    for p,row in d.iterrows():
        a=genes(disc.loc[p,'leadingEdge']);z=genes(row.leadingEdge);common=a&z
        pairs.append(dict(branch=b,pathway=p,discovery_evaluable=pd.notna(disc.loc[p,'NES']),external_evaluable=bool(row.eligible),discovery_size=disc.loc[p,'size'],external_size=row['size'],discovery_LE_n=len(a),external_LE_n=len(z),shared_LE_n=len(common),shared_LE=';'.join(sorted(common)),discovery_only_LE=';'.join(sorted(a-z)),external_only_LE=';'.join(sorted(z-a)),LE_Jaccard=len(common)/len(a|z) if a|z else np.nan))
        for g in sorted(a|z):
            members.append(dict(branch=b,pathway=p,gene=g,discovery_LE=g in a,external_LE=g in z,external_rank_available=g in rank.index,external_logFC=rank.loc[g,'logFC'] if g in rank.index else np.nan))
write(pd.DataFrame(pairs),'leading_edge_comparison');write(pd.DataFrame(members),'leading_edge_member_comparison')
sens=[];loo=[b for b in branches if b.startswith('LOO_')]
for p,base in p8.iterrows():
    d=allres[allres.pathway==p].set_index('branch');l=d.loc[loo];valid=l.NES.notna()
    r=dict(pathway=p,core17=bool(base.core17),P8_NES=base.NES,P8_padj17=base.padj_discovery17,P8_padj_all=base.padj_all,LOO_evaluable=int(valid.sum()),LOO_same_P8=int((np.sign(l.loc[valid,'NES'])==np.sign(base.NES)).sum()) if pd.notna(base.NES) else np.nan,LOO_NES_min=l.NES.min(),LOO_NES_max=l.NES.max(),LOO_primary_support=int(l.evidence_grade.eq('PRIMARY_SUPPORT').sum()),LOO_reversed=';'.join(l.index[valid&(np.sign(l.NES)!=np.sign(base.NES))]) if pd.notna(base.NES) else 'NA')
    for b in ['P8_depth','LOO_11','U7','U7_depth']:
        for c in ['NES','padj_discovery17','padj_all','evidence_grade']:r[b+'_'+c]=d.loc[b,c]
    r['P8_depth_NES_change']=d.loc['P8_depth','NES']-base.NES;r['U7_minus_same7_CU_NES']=d.loc['U7','NES']-d.loc['LOO_11','NES'];r['U7_depth_minus_U7_NES']=d.loc['U7_depth','NES']-d.loc['U7','NES'];sens.append(r)
sens=pd.DataFrame(sens);write(sens,'sensitivity_summary')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
figs=RUN/'figures';figs.mkdir(exist_ok=True)
def save(fig,name):
    for ext in ['png','pdf']:
        f=figs/f'{name}.{ext}';fig.savefig(f,dpi=200,bbox_inches='tight');shutil.copy2(f,ROOT/f'results/figures/{TASK}_{name}_v1.{ext}')
    plt.close(fig)
def label(p):return '\n'.join(textwrap.wrap(p,48))
# Static scientific figures: exact source table remains attached, no pathway-label selection.
for family,names in [('core17',core),('all41',list(disc.index))]:
    d=p8.loc[names];y=np.arange(len(names));fig,ax=plt.subplots(figsize=(12, max(7,len(names)*.34)))
    ax.scatter(d.discovery_NES,y-.12,color='#386A90',marker='s',s=28,label='GSE253903 discovery')
    for i,(_,r) in enumerate(d.iterrows()):
        sig=r.padj_discovery17<.05 if r.core17 else r.padj_all<.05
        if pd.notna(r.NES):ax.scatter(r.NES,i+.12,marker='o',s=32,facecolors='#B17B25' if sig else 'none',edgecolors='#B17B25')
        else:ax.text(0,i+.12,'NA',ha='center',fontsize=8)
    ax.scatter([],[],facecolors='#B17B25',edgecolors='#B17B25',label='GSE246315 P8; applicable BH < 0.05')
    ax.scatter([],[],facecolors='none',edgecolors='#B17B25',label='GSE246315 P8; applicable BH >= 0.05')
    ax.axvline(0,color='.45',lw=.7);ax.set_yticks(y,[label(p)+f'  [{int(p8.loc[p,"size"])} genes]' for p in names]);ax.invert_yaxis();ax.set_xlabel('NES (positive: candidate-associated higher ranking)');ax.set_title(f'Fixed {len(names)} programs: discovery vs external paired comparison')
    handles,labels=ax.get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower right',bbox_to_anchor=(.98,.015),fontsize=8,frameon=False)
    fig.text(.02,.02,'External coverage in brackets.\nCore17: primary-family BH; other sets: all-set BH.',fontsize=8,va='bottom')
    fig.tight_layout(rect=(0,.13,1,1));save(fig,f'{family}_NES_comparison')
fig,axs=plt.subplots(1,2,figsize=(11,5))
for ax,f in zip(axs,['core17','all41']):
    d=p8[p8.NES.notna()&p8.discovery_NES.notna()&((p8.core17)|(f=='all41'))];c=corr[(corr.branch=='P8')&(corr.family==f)].iloc[0]
    ax.scatter(d.discovery_NES,d.NES,s=40,facecolors='#386A90' if f=='core17' else 'none',edgecolors='#386A90')
    ax.axhline(0,color='.6',lw=.7);ax.axvline(0,color='.6',lw=.7);ax.set_xlim(-2.8,2.8);ax.set_ylim(-2.8,2.8);ax.set_xlabel('GSE253903 discovery NES');ax.set_ylabel('GSE246315 P8 NES');ax.set_title(f'{f}: {int(c.same_n)}/{int(c.n)} same direction\nPearson r={c.pearson:.3f}; Spearman rho={c.spearman:.3f}')
fig.suptitle('Program-level concordance (overlapping sets; descriptive coefficients)',fontsize=11);fig.tight_layout();save(fig,'NES_concordance_scatter')
mat=allres.pivot(index='pathway',columns='branch',values='NES').loc[core,branches]
fig,ax=plt.subplots(figsize=(13,9));im=ax.imshow(mat.values,aspect='auto',cmap='PuOr_r',vmin=-2.7,vmax=2.7);ax.set_yticks(range(17),[label(p) for p in core]);ax.set_xticks(range(12),branches,rotation=45,ha='right')
for i in range(17):
 for j,b in enumerate(branches):
    v=mat.iloc[i,j];s=allres[(allres.branch==b)&(allres.pathway==core[i])].iloc[0];ax.text(j,i,'NA' if pd.isna(v) else f'{v:.2f}'+('*' if s.padj_discovery17<.05 else ''),ha='center',va='center',fontsize=7,color='white' if abs(v)>1.8 else 'black')
ax.set_title('Core17: NES across existing DE branches (* primary-family BH < 0.05)');fig.colorbar(im,ax=ax,label='NES',fraction=.025);fig.tight_layout();save(fig,'core17_sensitivity')
summary=dict(status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW',primary=p8[p8.core17].evidence_grade.value_counts().to_dict(),nonprimary=p8[~p8.core17].evidence_grade.value_counts().to_dict(),primary_testable=int((p8.core17&p8.eligible).sum()),all_testable=int(p8.eligible.sum()),correlations=corr[corr.branch=='P8'].to_dict('records'),checks=len(qc),check_failures=0,models_refit=0,expression_read=False)
(OUT/'review_receipt.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(summary,ensure_ascii=False,indent=2))
