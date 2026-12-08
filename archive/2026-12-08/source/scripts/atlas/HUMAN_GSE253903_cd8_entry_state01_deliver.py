"""Summarize already extracted Phase A evidence and render requested static QC figures.
No expression-object reads or scientific reclassification. No Phase B.
"""
import hashlib,json,shutil,sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/run01'
SRC=RUN/'remote/phase_a';LOCAL=RUN/'delivery01'
PREFIX='HUMAN-GSE253903-CD8-ENTRY-STATE-01'

def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
def copy(src,dst):
    dst.parent.mkdir(parents=True,exist_ok=True)
    if dst.exists():assert sha(src)==sha(dst),str(dst)
    else:shutil.copy2(src,dst)
def tablemd(df):
    cols=list(df.columns)
    return '\n'.join(['| '+' | '.join(map(str,cols))+' |','| '+' | '.join(['---']*len(cols))+' |']+['| '+' | '.join(str(x) for x in row)+' |' for row in df.itertuples(index=False,name=None)])

def main():
    assert json.loads((SRC/'exit.json').read_text())['exit']==0
    receipt=json.loads((SRC/'receipt.json').read_text());assert receipt['phase_b_started'] is False
    LOCAL.mkdir(exist_ok=False)
    ev=pd.read_csv(SRC/'entry_cell_evidence.csv.gz');p=ev[ev.review_origin.eq('P_PROVISIONAL_CD8')].copy();o=ev[ev.review_origin.eq('O_OUTSIDE_INITIAL_ENTRY')].copy()
    design=pd.read_csv(ROOT/'results/tables/HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_sample_design_v1.csv')
    names=dict(zip(design.gsm,design.author_sample));samples=list(design.gsm)
    assert len(p)==4179 and not ev.cell_key.duplicated().any() and set(p.cell_key).isdisjoint(o.cell_key)
    original=pd.read_csv(ROOT/'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/resume01/remote/coarse/barcode_coarse_annotation.csv.gz')
    assert set(original.loc[original.provisional_CD8,'cell_key'])==set(p.cell_key)
    known=['gsm','feasibility_cluster','provisional_CD8','singlet_eligible','gamma_delta_low_signal','NK_associated_flag','nFeature','nCount','percent_mt','scrublet_score']
    j=ev[['cell_key']+known].merge(original[['cell_key']+known],on='cell_key',validate='one_to_one',suffixes=('_new','_old'))
    for c in known:
        a,b=j[c+'_new'],j[c+'_old']
        if pd.api.types.is_numeric_dtype(a):assert np.allclose(a,b,rtol=0,atol=1e-10,equal_nan=True),c
        else:assert a.equals(b),c
    gamma=['TRDC','TRGC1','TRGC2'];extra=['TRDV1','TRDV2','TRDV3','TRGV9']
    counts=p[['observed_count_'+g for g in gamma+extra]]
    assert ((counts[['observed_count_'+g for g in gamma]]>0).sum(axis=1)==p.n_gamma_core_detected).all()
    summary={
        'P':len(p),'O':len(o),'review_total':len(ev),'proposed_P':{str(k):int(v) for k,v in p.proposed_entry_action.value_counts().items()},
        'O_proposals':{str(k):int(v) for k,v in o.proposed_entry_action.value_counts().items()},'proposed_recovery':int(ev.proposed_recovery.sum()),
        'P_gamma_single':int(p.single_gamma_gene_detected.sum()),'P_gamma_single_ge2':int((p.single_gamma_gene_detected & p.gamma_core_max_UMI.ge(2)).sum()),
        'P_NK':int(p.NK_associated_flag.sum()),'P_outside':int((~p.T_enriched_cluster).sum()),'P_one_T':int(p.t_genes_detected.eq(1).sum()),
        'P_added_gamma_codetection':int(p.additional_gamma_codetection_review.sum()),'P_innate_codetection':int(p.innate_codetection_review.sum()),
        'P_regulatory_codetection':int(p.regulatory_codetection_review.sum()),'P_action_not_membership_freeze':True,
        'M0_checks':len(pd.read_csv(RUN/'remote/M0/qc_checks.csv')),'PhaseA_checks':len(pd.read_csv(SRC/'qc_checks.csv')),
        'source_sha_unchanged':receipt['source_sha256_pre']==receipt['source_sha256_post'],'real_RDS_reads':receipt['real_RDS_reads'],
        'source_key_closure_independently_checked':len(j),'no_phase_b':True,
    }
    resolution=pd.read_csv(SRC/'marker_feature_resolution.csv');summary['marker_count']=resolution.gene.nunique();summary['feature_status_counts']={str(k):int(v) for k,v in resolution.status.value_counts().items()}
    # Exact observed combinations, not inferred receptor pairing or subtype labels.
    p['gamma_detected_combination']=counts.apply(lambda r:'+'.join(g for g in gamma+extra if r['observed_count_'+g]>0) or 'none_detected',axis=1)
    combos=p.groupby(['gamma_detected_combination','proposed_entry_action'],dropna=False).size().rename('n').reset_index()
    combos.to_csv(LOCAL/'gamma_detected_combinations.csv',index=False)
    sample=p.groupby(['gsm','proposed_entry_action']).size().unstack(fill_value=0).reindex(samples,fill_value=0)
    sample['P_total']=sample.sum(axis=1);sample.insert(0,'author_sample',[names[s] for s in sample.index]);sample.reset_index().to_csv(LOCAL/'sample_entry_proposals.csv',index=False)
    hold=p[p.proposed_entry_action.eq('HOLD_LINEAGE_OR_QUALITY')]
    hcols=['cell_key','gsm','feasibility_cluster','nFeature','nCount','percent_mt','t_genes_detected','n_alpha_beta_constant_detected','gamma_detected_combination','additional_gamma_codetection_review','innate_codetection_review','regulatory_codetection_review','nn_T_evidence_fraction','nn_P_fraction','reason_code']+['observed_count_'+g for g in ['CD3D','CD3E','CD8A','CD8B','TRDC','TRGC1','TRGC2','TRDV1','TRDV2','TRDV3','TRGV9','SLC4A10','KLRB1','TRAV1-2','FOXP3','IL2RA']]
    hold[hcols].to_csv(LOCAL/'P_additional_codetection_HOLD_review.csv',index=False)
    # Additional summary questions use fixed existing categories; no new scientific gates.
    summary['O_original_categories']={str(k):int(v) for k,v in o.coarse_identity.value_counts().items()}
    summary['P35_proposals']={str(k):int(v) for k,v in p.loc[~p.T_enriched_cluster,'proposed_entry_action'].value_counts().items()}
    summary['P88_proposals']={str(k):int(v) for k,v in p.loc[p.t_genes_detected.eq(1),'proposed_entry_action'].value_counts().items()}
    summary['hold_samples']={str(k):int(v) for k,v in hold.gsm.value_counts().items()}
    dump(LOCAL/'summary.json',summary)
    # The frozen task explicitly requests static research figures, not a dashboard.
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.dpi':300})
    figpaths=[]
    def savefig(fig,name):
        for ext in ['png','pdf']:
            dest=ROOT/'results/figures'/f'{PREFIX}_{name}.{ext}';assert not dest.exists();fig.savefig(dest,bbox_inches='tight');figpaths.append(dest)
        plt.close(fig)
    colors={'KEEP':'#35648b','KEEP_WITH_BOUNDARY_FLAG':'#c38a3c','HOLD_LINEAGE_OR_QUALITY':'#876a91'}
    fig,axs=plt.subplots(1,2,figsize=(13,5.2),gridspec_kw={'width_ratios':[1,1.25]})
    bins=p.single_gamma_stratum.value_counts().reindex(['NO_CORE_GAMMA_DETECTED','SINGLE_CORE_GENE_1_UMI','SINGLE_CORE_GENE_GE2_UMI','MULTIPLE_CORE_GENES'],fill_value=0)
    labs=['No core gamma detected','One core gene: 1 UMI','One core gene: >=2 UMI','Multiple core genes']
    axs[0].barh(labs,bins,color=['#81939e','#c9a567','#ad8243','#876a91']);axs[0].invert_yaxis();axs[0].set_xlabel('Cells in original provisional CD8 P');axs[0].set_xlim(0,max(bins)*1.18)
    for i,n in enumerate(bins):axs[0].text(n+15,i,str(n),va='center')
    axs[0].set_title('A  Core gamma transcript detection')
    for action in colors:
        q=p[p.proposed_entry_action.eq(action)];axs[1].scatter(np.log1p(q.gamma_core_max_UMI),np.log1p(q.observed_count_CD8B),s=9,alpha=.45,label=action.replace('KEEP_WITH_BOUNDARY_FLAG','Keep + boundary flag').replace('HOLD_LINEAGE_OR_QUALITY','Review hold').replace('KEEP','Keep'),color=colors[action])
    axs[1].set(xlabel='log1p(max TRDC/TRGC1/TRGC2 count)',ylabel='log1p(CD8B count)',title='B  Transcript co-detection; not receptor pairing')
    axs[1].legend(fontsize=8,loc='upper right');fig.suptitle('GSE253903 | Phase A RNA boundary evidence | P = 4,179',y=1.02)
    fig.text(.02,-.04,'Raw measured counts; marks can overlap. Single gamma gene detection is not a gamma-delta diagnosis.\nRecommendations are not a frozen entry; source GSM is the working unit.',fontsize=9)
    fig.tight_layout();savefig(fig,'01_gamma_boundary')
    bm=pd.read_csv(SRC/'boundary_marker_by_sample.csv')
    roles=['P_all','P_NK_flag','P_outside_T_cluster','O_outside_entry','gamma_boundary_context','crosslineage_context','nonT_NK_myeloid_context']
    gg=['CD3D','CD3E','TRAC','TRBC1','TRBC2','CD8A','CD8B','TRDC','TRGC1','TRGC2','KLRD1','KLRC1','KLRF1','FCER1G','TYROBP','NKG7','GNLY','LST1','LYZ','CSF1R']
    b=bm[bm.role.isin(roles)&bm.gene.isin(gg)]
    pooled=b.groupby(['role','gene'])[['n_measured','n_detected']].sum();pooled['pct']=100*pooled.n_detected/pooled.n_measured.replace(0,np.nan)
    heat=pooled.pct.unstack().reindex(index=roles,columns=gg)
    fig,ax=plt.subplots(figsize=(13,5.2));im=ax.imshow(heat,aspect='auto',cmap='Blues',vmin=0,vmax=100)
    counts_role=b.groupby('role').n_cells.sum()/len(gg)
    ax.set_yticks(range(len(roles)),[r.replace('_',' ')+' (n='+str(int(counts_role[r]))+')' for r in roles]);ax.set_xticks(range(len(gg)),gg,rotation=60,ha='right')
    ax.set_title('GSE253903 | T/CD8, gamma, NK and myeloid context');fig.colorbar(im,ax=ax,label='Detected among measured cells (%)',shrink=.8)
    fig.text(.02,-.04,'Pooled descriptive detection, not independent replicate inference; rows overlap. Source-level values are supplied separately.\nThe original non-T/NK operational category is NOT an annotated NK population.',fontsize=9);fig.tight_layout();savefig(fig,'02_lineage_competition')
    fig,axs=plt.subplots(1,2,figsize=(13,6.2),gridspec_kw={'width_ratios':[1.3,1]})
    arr=[p.loc[p.gsm.eq(g),'nFeature'].to_numpy() for g in samples]
    axs[0].boxplot(arr,orientation='horizontal',tick_labels=[names[g] for g in samples],showfliers=False,patch_artist=True,boxprops={'facecolor':'#d9e5ec'},medianprops={'color':'#333333'})
    outside=p[~p.T_enriched_cluster]
    for i,g in enumerate(samples,1):
        q=outside[outside.gsm.eq(g)];axs[0].scatter(q.nFeature,np.full(len(q),i),s=28,facecolors='none',edgecolors='#9c6636',zorder=3)
    axs[0].set(xlabel='Detected genes (nFeature)',title='A  Original P distribution; 35 outside-cluster cells')
    q=outside.copy();qq=q.groupby('feasibility_cluster').size().sort_index();axs[1].bar([str(x) for x in qq.index],qq.values,color='#9c6636');axs[1].set(xlabel='Frozen coarse cluster (not a CD8 state)',ylabel='Outside-cluster provisional CD8 cells',title='B  All 35 cells retained for review')
    for i,n in enumerate(qq):axs[1].text(i,n+.25,str(n),ha='center',fontsize=9)
    axs[1].set_ylim(0,max(qq)*1.2);fig.suptitle('GSE253903 | Within-source quality and outside-cluster context',y=1.01)
    fig.text(.02,-.03,'Boxes: original provisional CD8, not biological replicates; circles: outside T-enriched coarse clusters.\nNo new QC cutoff or cluster is fitted. All 35 have a keyed evidence table; clinical patient links remain NA.',fontsize=9);fig.tight_layout();savefig(fig,'03_outside_cluster_quality')
    copylist=['marker_feature_resolution.csv','entry_cell_evidence.csv.gz','outside_cluster_and_recovery_review.csv','P_35_outside_cluster_evidence.csv','saved_neighbor_context.csv','universe_membership.csv.gz','flag_overlap.csv','entry_transition_by_sample.csv','boundary_marker_by_sample.csv','boundary_quality_by_sample.csv','qc_checks.csv']
    for name in copylist:copy(SRC/name,ROOT/'results/tables'/f'{PREFIX}_{name}')
    for name in ['sample_entry_proposals.csv','gamma_detected_combinations.csv','P_additional_codetection_HOLD_review.csv']:copy(LOCAL/name,ROOT/'results/tables'/f'{PREFIX}_{name}')
    qcs=pd.read_csv(SRC/'qc_checks.csv');assert qcs['pass'].all()
    checks=[('P_exact_keys_4179',True),('P_O_disjoint',True),('entry_keys_unique',True),('original_metadata_values_unchanged',True),('gamma_detected_count_reconciled',True),('phase_b_not_started',True),('source_RDS_hash_unchanged',summary['source_sha_unchanged'])]
    lock=json.loads((RUN/'task_freeze.start_snapshot.json').read_text())
    input_checks=[]
    for x in [lock['taskbook']]+lock['inputs']:
        actual=sha(ROOT/x['path']);assert actual==x['sha256'];input_checks.append(dict(path=x['path'],pre_sha256=x['sha256'],post_sha256=actual,unchanged=True))
    dump(LOCAL/'input_post_integrity.json',input_checks)
    pd.DataFrame(checks,columns=['check','pass']).to_csv(LOCAL/'local_delivery_QA.csv',index=False)
    copy(LOCAL/'local_delivery_QA.csv',ROOT/'results/tables'/f'{PREFIX}_local_delivery_QA.csv')
    print(json.dumps(summary,ensure_ascii=False,indent=2));print('FIGURES_RENDERED',len(figpaths),'VISUAL_QA_PENDING')

if __name__=='__main__':main()
