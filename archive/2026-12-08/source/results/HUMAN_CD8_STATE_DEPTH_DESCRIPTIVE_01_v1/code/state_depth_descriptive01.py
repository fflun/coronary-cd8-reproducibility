"""Descriptive joins of frozen outputs only. No fitting, enrichment or tests."""
from pathlib import Path
import json,hashlib,datetime,shutil,sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]
S=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1'
W=R/'results/HUMAN_CD8_STATE_DEPTH_DESCRIPTIVE_01_v1'
P=R/'results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1'
for d in ['tables','reports','figures','code','receipts','inputs','logs']:(W/d).mkdir(exist_ok=True)
sources={};checks=[];blocks=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def reg(p):
 p=Path(p);rel=p.relative_to(R).as_posix();h=sha(p)
 if rel in sources:assert sources[rel]['sha256']==h,rel
 sources[rel]=dict(path=rel,bytes=p.stat().st_size,sha256=h);return p
def rd(p):return pd.read_csv(reg(p),float_precision='round_trip')
def js(p):return json.loads(reg(p).read_text(encoding='utf-8'))
def put(n,v):(W/n).write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
def csv(d,n):d.to_csv(W/'tables'/n,index=False,encoding='utf-8-sig',na_rep='NA')
def ck(n,v):
 checks.append(dict(check=n,passed=bool(v)))
 if not v:raise AssertionError(n)
spec=js(S/'inputs/COHORTS.json');sets=js(S/'inputs/SIX_SETS.json');union=sorted(set().union(*map(set,sets.values())))
ck('six fixed sizes',[len(sets[x]) for x in sets]==[200,97,73,127,24,196]);ck('unique union224',len(union)==224)
original_manifest=js(S/'DELIVERY_MANIFEST.json')['files'];old_hashes=js(S/'inputs/PROTECTED_HASHES.json')
baseline=rd(R/'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/tables/ALL24_SIX_SET_RESULTS.csv');baseline['cohort']=baseline.analysis_id.replace({'GSE253903_ABref_C1':'GSE253903'})
depth=rd(S/'tables/ALL24_DEPTH_SIX_SET_RESULTS.csv')
historical=rd(P/'tables/IFNG200_four_cohort_comparison.csv');status=rd(P/'tables/IFN224_members_all_comparisons.csv');status=status[status.role=='PRIMARY'].copy()
old11=set(historical.loc[historical.shared4_tested_negative,'gene']);old5=set(historical.loc[historical.LE_cohorts_n==4,'gene'])
ck('historical11',len(old11)==11);ck('historical5',old5=={'CD74','GZMA','HLA-A','HLA-DRB1','PSMB9'})
reg(P/'reports/ONE_PAGE.md');reg(P/'reports/STAGE2_PREPARATION.md')
reg(R/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/primary/fit_receipt.json')
reg(R/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/HUMAN_GSE253903_patient_function_analysis_v1.R')
for n in ['reports/RESULTS.md','reports/METHODS.md','inputs/RUN_CONFIG.json','code/ifn_sensitivity.R','code/state_depth01_model.R']:reg(S/n)
shutil.copyfile(S/'inputs/SIX_SETS.json',W/'inputs/SIX_SETS.json')
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copyfile(R/n,W/'inputs'/('ADMIN_BEFORE_'+n))
categories=['N_to_N_closer','N_to_N_away','N_to_N_equal','N_to_P','N_to_Z','P_to_N','P_to_P','P_to_Z','Z_to_N','Z_to_P','Z_to_Z']
def sign(v):return np.where(v<0,'N',np.where(v>0,'P','Z'))
def summary(g,co,label,defined):
 t=g[g.comparable].copy();row=dict(cohort=co,scope=label,defined_members=defined,comparable=len(t),missing_or_unavailable=defined-len(t))
 for cat in categories:row[cat]=int((t.change_category==cat).sum())
 for oldsign in ['N','P','Z']:row['baseline_'+oldsign]=int((t.sign_baseline==oldsign).sum())
 for newsign in ['N','P','Z']:row['depth_'+newsign]=int((t.sign_depth==newsign).sum())
 for what in ['CLOSER','AWAY','SAME']:row['baseline_negative_absolute_'+what+'_including_flips']=int(((t.sign_baseline=='N')&(t.absolute_change==what)).sum())
 for what in ['TOWARD_POSITIVE_END','TOWARD_NEGATIVE_END','UNCHANGED']:row['rank_'+what]=int((t.rank_movement==what).sum())
 row['exact_equal_logFC']=int((t.delta_logFC==0).sum())
 ck(co+' '+label+' partition sum',sum(row[c] for c in categories)==len(t))
 return row
allbg=[];allmembers=[];sums=[];allunique=[];scopes=[]
for s in spec:
 co=s['cohort']
 try:
  b=rd(R/s['rank_path']).rename(columns={'submitted_symbol':'symbol'});a=rd(S/co/'FULL_NONDEFINITION_RANK.csv')
  ck(co+' baseline hash',sha(R/s['rank_path'])==old_hashes[s['rank_path']])
  ck(co+' depth frozen hash',sha(S/co/'FULL_NONDEFINITION_RANK.csv')==original_manifest[co+'/FULL_NONDEFINITION_RANK.csv']['sha256'])
  for label,t in [('baseline',b),('depth',a)]:
   ck(co+' '+label+' unique identity',t.feature_id.is_unique and t.symbol.is_unique and t[['feature_id','symbol']].notna().all().all())
   ck(co+' '+label+' finite effects',np.isfinite(t[['logFC','PValue','F']]).all().all())
  ck(co+' same full background',len(a)==len(b)==s['full_nondefinition_rank_n'] and set(a.feature_id)==set(b.feature_id))
  qcol='FDR' if co=='GSE253903' else 'q_BH_full_nondefinition'
  ck(co+' original q available',qcol in b and b[qcol].notna().all())
  for t in [b,a]:
   t.sort_values(['logFC','symbol'],ascending=[False,True],kind='stable',inplace=True);t['rank']=np.arange(1,len(t)+1);t['normalized_rank']=(t['rank']-1)/(len(t)-1)
  # Feature-id join, then require exact symbol identity. No synonym mapping.
  cols=['feature_id','symbol','logFC','PValue','F','rank','normalized_rank']
  b=b[cols+[qcol]].rename(columns={qcol:'gene_q_existing'})
  a=a[cols].copy();a['gene_q_existing']=np.nan
  g=b.merge(a,on='feature_id',suffixes=('_baseline','_depth'),validate='one_to_one')
  ck(co+' symbols unchanged',(g.symbol_baseline==g.symbol_depth).all())
  g=g.rename(columns={'symbol_baseline':'gene'}).drop(columns='symbol_depth');g.insert(0,'cohort',co);g['comparable']=True
  g['sign_baseline']=sign(g.logFC_baseline);g['sign_depth']=sign(g.logFC_depth)
  g['delta_logFC']=g.logFC_depth-g.logFC_baseline;g['delta_abs_logFC']=abs(g.logFC_depth)-abs(g.logFC_baseline)
  g['absolute_change']=np.where(g.delta_abs_logFC<0,'CLOSER',np.where(g.delta_abs_logFC>0,'AWAY','SAME'))
  g['change_category']=g.sign_baseline+'_to_'+g.sign_depth
  nn=(g.sign_baseline=='N')&(g.sign_depth=='N')
  g.loc[nn,'change_category']='N_to_N_'+g.loc[nn,'absolute_change'].map({'CLOSER':'closer','AWAY':'away','SAME':'equal'})
  g['rank_delta']=g.rank_depth-g.rank_baseline;g['normalized_rank_delta']=g.normalized_rank_depth-g.normalized_rank_baseline
  g['rank_movement']=np.where(g.rank_delta<0,'TOWARD_POSITIVE_END',np.where(g.rank_delta>0,'TOWARD_NEGATIVE_END','UNCHANGED'))
  g['full_rank_N']=len(g);g['in_IFN224']=g.gene.isin(union);g['in_gamma200']=g.gene.isin(sets['gamma_full'])
  g['historical_selected_shared_LE5']=g.gene.isin(old5);g['historical_selected_negative11']=g.gene.isin(old11)
  g['baseline_source']=s['rank_path'];g['depth_source']=(S/co/'FULL_NONDEFINITION_RANK.csv').relative_to(R).as_posix()
  g['gene_P_method']='EXISTING_PAIRED_EDGER_QLF_AB_MINUS_CU'
  g['baseline_gene_q_scope']=f'EXISTING_BH_FULL_NONDEFINITION_{len(g)}_GENES_WITHIN_COHORT'
  g['depth_gene_q_status']='NOT_COMPUTED_IN_APPROVED_SINGLE_D_RUN'
  scopes.append(dict(cohort=co,level='gene',baseline_P='paired edgeR QLF AB-CU',depth_P='paired edgeR QLF AB-CU conditional on D',baseline_q_column=qcol,baseline_q_family_n=len(g),baseline_q_scope='full nondefinition gene family within this cohort',depth_q='NOT_COMPUTED',baseline_source=s['rank_path'],depth_source=g.depth_source.iloc[0]))
  ug=pd.DataFrame({'gene':union}).merge(g,on='gene',how='left',validate='one_to_one');ug['cohort']=co;ug['comparable']=ug.feature_id.notna()
  hs=status[status.cohort==co][['gene','status','testable']].rename(columns={'status':'previous_availability_status','testable':'previous_testable'})
  ck(co+' historical status unique',len(hs)==224 and hs.gene.is_unique)
  ug=ug.merge(hs,on='gene',validate='one_to_one');ck(co+' historical availability consistent',(ug.comparable==ug.previous_testable).all())
  ug['comparison_status']=np.where(ug.comparable,'COMPARABLE_BOTH_FULL_RANKS','NOT_IN_EITHER_NONDEFINITION_RANK')
  ug['historical_selected_shared_LE5']=ug.gene.isin(old5);ug['historical_selected_negative11']=ug.gene.isin(old11)
  ug['baseline_source']=s['rank_path'];ug['depth_source']=g.depth_source.iloc[0]
  ug['baseline_gene_q_scope']=g.baseline_gene_q_scope.iloc[0];ug['depth_gene_q_status']='NOT_COMPUTED_IN_APPROVED_SINGLE_D_RUN'
  memberparts=[]
  for path,genes in sets.items():
   x=ug[ug.gene.isin(genes)].copy();x.insert(1,'pathway',path)
   for label,pr in [('baseline',baseline),('depth',depth)]:
    rr=pr[(pr.cohort==co)&(pr.pathway==path)];ck(co+' '+path+' '+label+' program identity',len(rr)==1);rr=rr.iloc[0]
    ck(co+' '+path+' '+label+' coverage',int(x.comparable.sum())==rr.covered_n)
    le=set(rr.leading_edge.split(';')) if isinstance(rr.leading_edge,str) else set()
    ck(co+' '+path+' '+label+' LE subset',le<=set(x.loc[x.comparable,'gene']))
    x['LE_status_'+label]=np.where(~x.comparable,'MEMBER_NOT_IN_RANK',np.where(not bool(rr.eligible),'PATHWAY_NOT_TESTED',np.where(x.gene.isin(le),'IN_LE','NOT_IN_LE')))
    x['LE_'+label]=[pd.NA if v in ['MEMBER_NOT_IN_RANK','PATHWAY_NOT_TESTED'] else v=='IN_LE' for v in x['LE_status_'+label]]
    for c in ['NES','pval','q_BH_sensitivity','covered_n','eligible']:x['program_'+c+'_'+label]=rr[c]
    g['LE_status_'+path+'_'+label]=np.where(~g.gene.isin(genes),'NOT_MEMBER',np.where(not bool(rr.eligible),'PATHWAY_NOT_TESTED',np.where(g.gene.isin(le),'IN_LE','NOT_IN_LE')))
   x['program_q_scope']='EXISTING_BH_SIX_PLANNED_PER_COHORT_INCLUDING_NA_NOT_GLOBAL'
   x['program_baseline_source']='results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/tables/ALL24_SIX_SET_RESULTS.csv'
   x['program_depth_source']='results/HUMAN_CD8_STATE_DEPTH_01_v1/tables/ALL24_DEPTH_SIX_SET_RESULTS.csv'
   memberparts.append(x);sums.append(summary(x,co,path,len(genes)))
  allbg.append(g);allunique.append(ug);allmembers.extend(memberparts);sums.append(summary(g,co,'ALL_NONDEFINITION_BACKGROUND',len(g)));sums.append(summary(ug,co,'IFN224_UNIQUE_UNION',224))
 except (AssertionError,KeyError,ValueError) as e:
  blocks.append(dict(cohort=co,reason=str(e),action='Corresponding comparison paused; frozen inputs unchanged'))
  continue
if not allbg:put('receipts/BLOCKERS.json',blocks);raise RuntimeError('All comparisons blocked')
bg=pd.concat(allbg,ignore_index=True);u=pd.concat(allunique,ignore_index=True);members=pd.concat(allmembers,ignore_index=True);sm=pd.DataFrame(sums)
csv(bg,'ALL_NONDEFINITION_GENE_COMPARISON.csv');csv(u,'IFN224_UNIQUE_MEMBERS_COMPARISON.csv');csv(members,'SIX_SET_ALL_MEMBERS_COMPARISON.csv');csv(sm,'DESCRIPTIVE_COUNTS.csv');csv(pd.DataFrame(scopes),'P_Q_PROVENANCE.csv')
selected=members[(members.pathway=='gamma_full')&(members.historical_selected_negative11|members.historical_selected_shared_LE5)].copy();selected['selection_scope']='HISTORICAL_DATA_SELECTED_DESCRIPTION_ONLY_NOT_INDEPENDENT_VALIDATION';csv(selected,'HISTORICAL_SELECTED_LISTS_ONLY.csv')
put('inputs/HISTORICAL_LISTS.json',dict(source=(P/'tables/IFNG200_four_cohort_comparison.csv').relative_to(R).as_posix(),shared_LE5=sorted(old5),negative11=sorted(old11),selection='Previously selected from baseline original41 gamma result; not reselected using single-D or six-set LE'))
# Preserve original descriptive and program reports as source copies, no recalculation.
for n in ['FAS_BACKGROUND_DESCRIPTION.csv','FAS_PATIENT_PAIRED_DELTAS.csv','FAS_PATIENT_ARM_DESCRIPTION.csv','DESIGN_DIAGNOSTICS.csv','BASELINE_VS_DEPTH_ALL24.csv','ALL24_DEPTH_SIX_SET_RESULTS.csv']:
 p=reg(S/'tables'/n);shutil.copyfile(p,W/'tables'/('EXISTING_'+n));ck('copy '+n,sha(p)==sha(W/'tables'/('EXISTING_'+n)))
p=reg(S/'figures/FAS_PATIENT_PAIRS.png');shutil.copyfile(p,W/'figures/EXISTING_FAS_PATIENT_PAIRS.png')
p=reg(P/'tables/STAGE2_depth_overlap_description.csv');shutil.copyfile(p,W/'tables/EXISTING_DEPTH_SUPPORT.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none'})
cos=[s['cohort'] for s in spec if s['cohort'] in set(bg.cohort)]
for typ in ['logFC','normalized_rank']:
 fig,axs=plt.subplots(2,2,figsize=(10,8.7))
 for ax,co in zip(axs.flat,cos):
  g=bg[bg.cohort==co];h=g[g.in_gamma200]
  ax.scatter(g[typ+'_baseline'],g[typ+'_depth'],s=8,color='#bac1c6',alpha=.45,rasterized=True,label=f'All background ({len(g)})')
  ax.scatter(h[typ+'_baseline'],h[typ+'_depth'],s=19,color='#c06822',alpha=.85,label=f'All covered gamma200 ({len(h)})')
  if typ=='logFC':
   lo=min(g.logFC_baseline.min(),g.logFC_depth.min());hi=max(g.logFC_baseline.max(),g.logFC_depth.max());pad=(hi-lo)*.04;lims=(lo-pad,hi+pad);ax.axhline(0,color='#ddd',lw=.8);ax.axvline(0,color='#ddd',lw=.8)
  else:lims=(-.03,1.03)
  ax.plot(lims,lims,'--',lw=1,color='#555');ax.set_xlim(lims);ax.set_ylim(lims);ax.set_aspect('equal',adjustable='box');ax.set_title(co);ax.set_xlabel('Baseline '+typ);ax.set_ylabel('Single-D '+typ);ax.legend(fontsize=7,loc='upper left')
 fig.suptitle('Stored AB-minus-CU coefficients' if typ=='logFC' else 'Relative positions in the complete nondefinition background',fontsize=15)
 foot='Source: frozen edgeR output tables; every background gene shown. Unit = gene within cohort.\nDescriptive only: no regression, correlation test, new P/q or effect-size threshold. STATE_DEPTH_DESCRIPTIVE_01_v1'
 if typ=='normalized_rank':foot='Rank=(ordinal rank-1)/(N-1); 0=most positive, 1=most negative. Sorting: logFC descending, then symbol.\nEvery background gene shown; positions are relative, not expression magnitudes. No tests. STATE_DEPTH_DESCRIPTIVE_01_v1'
 fig.text(.04,.025,foot,fontsize=8);fig.tight_layout(rect=(0,.10,1,.95));fig.savefig(W/'figures'/('GENE_'+typ+'.png'),dpi=180);fig.savefig(W/'figures'/('GENE_'+typ+'.svg'));plt.close(fig)
fig,axs=plt.subplots(2,2,figsize=(12,8.5));paths=list(sets);labels=['gamma200','alpha97','shared73','gamma-only127','alpha-only24','gamma196']
cats=['N_to_N_closer','N_to_N_away','N_to_N_equal','N_to_P','P_to_N','P_to_P','EXACT_ZERO_INVOLVED'];colors=['#83b7d1','#285a7f','#9b8ab6','#dc8a35','#a34e55','#c4c8ca','#4c8764'];labs=['Negative kept: closer to 0','Negative kept: farther from 0','Negative kept: identical','Negative to positive','Positive to negative','Positive kept','Exact zero involved']
for ax,co in zip(axs.flat,cos):
 t=sm[(sm.cohort==co)&sm.scope.isin(paths)].set_index('scope').reindex(paths);t['EXACT_ZERO_INVOLVED']=t[['N_to_Z','P_to_Z','Z_to_N','Z_to_P','Z_to_Z']].sum(axis=1);left=np.zeros(6)
 for cat,col,lab in zip(cats,colors,labs):ax.barh(np.arange(6),t[cat],left=left,color=col,label=lab);left+=t[cat].to_numpy()
 for j,(_,row) in enumerate(t.iterrows()):ax.text(row.comparable+1,j,f'{int(row.comparable)}/{int(row.defined_members)}',va='center',fontsize=8)
 ax.set_yticks(range(6),labels);ax.invert_yaxis();ax.set_xlim(0,max(t.comparable)*1.3);ax.set_title(co);ax.set_xlabel('Number of comparable genes');ax.spines[['top','right']].set_visible(False)
handles,leg=axs.flat[0].get_legend_handles_labels();fig.legend(handles,leg,loc='lower center',ncol=3,fontsize=8,bbox_to_anchor=(.5,.055));fig.suptitle('All fixed-set members: coefficient direction and distance from zero',fontsize=14)
fig.text(.03,.015,'Labels=comparable/defined; missing members retained in tables, never counted as zero. Sets overlap. Strict arithmetic signs; no minimum change.\nSource: existing paired edgeR coefficients, no new tests. Unit=gene within cohort/set. STATE_DEPTH_DESCRIPTIVE_01_v1',fontsize=8)
fig.tight_layout(rect=(0,.16,1,.95));fig.savefig(W/'figures/SIX_SET_DIRECTION_COUNTS.png',dpi=180);fig.savefig(W/'figures/SIX_SET_DIRECTION_COUNTS.svg');plt.close(fig)
for rel,info in sources.items():ck('source unchanged '+rel,sha(R/rel)==info['sha256'])
for rel,info in sources.items():
 p=Path(rel)
 try:sr=p.relative_to(S.relative_to(R)).as_posix()
 except ValueError:continue
 if sr in original_manifest:ck('source matches delivery '+sr,info['sha256']==original_manifest[sr]['sha256'])
ck('full output unique',not bg[['cohort','feature_id']].duplicated().any());ck('member output unique',not members[['cohort','pathway','gene']].duplicated().any())
ck('planned members completeness',len(members)==717*len(cos));ck('union completeness',len(u)==224*len(cos))
ck('new gene q all missing',bg.gene_q_existing_depth.isna().all());ck('no missing filled as zero',members.loc[~members.comparable,['logFC_baseline','logFC_depth','PValue_baseline','PValue_depth']].isna().all().all())
csv(pd.DataFrame(sources.values()),'SOURCE_MANIFEST.csv');csv(pd.DataFrame(checks),'QA_CHECKS.csv')
put('receipts/COMPARISON_COMPLETE.json',dict(status='COMPLETE' if not blocks else 'PARTIAL_WITH_BLOCKED_COMPARISONS',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),cohorts=cos,full_background_rows=len(bg),unique_member_rows=len(u),sixset_member_rows=len(members),checks=len(checks),source_files=len(sources),blocks=blocks,DE=0,GSEA=0,new_tests=0,new_q=0,source_RDS_reads=0,network=0))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print(sm[sm.scope=='gamma_full'].to_string(index=False));print('HISTORICAL11',sorted(old11));print('BLOCKS',blocks);print('QA',len(checks),'SOURCES',len(sources))
