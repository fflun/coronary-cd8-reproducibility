"""Summarize completed fits and exact FAS export; no fits, tests or connections."""
from pathlib import Path
import json, hashlib, datetime, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R=Path(__file__).resolve().parents[1]
W=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(n): return pd.read_csv(W/n)
def js(n): return json.loads((W/n).read_text(encoding='utf-8'))
def put(n,v): (W/n).write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
def csv(d,n): d.to_csv(W/'tables'/n,index=False,encoding='utf-8-sig',na_rep='NA')
checks=[]
def ck(name,ok):
 checks.append(dict(check=name,pass_=bool(ok)))
 if not ok: raise AssertionError(name)
cfg=js('inputs/RUN_CONFIG.json');spec=js('inputs/COHORTS.json');sets=js('inputs/SIX_SETS.json')
for p,h in js('inputs/PROTECTED_HASHES.json').items(): ck('source_sha '+p,sha(R/p)==h)
ck('config_preflight',sha(W/'inputs/RUN_CONFIG.json')==js('receipts/ENVIRONMENT_PREFLIGHT.json')['config_sha256'])
rows=[];diags=[];librows=[]
for s in spec:
 co=s['cohort']; rec=js(f'{co}/INPUT_READY.json'); end=js(f'{co}/COMPLETE.json')
 ck(co+' completed_once',end['status']=='COMPLETE' and end['real_DE']==end['real_GSEA']==1)
 ck(co+' config_fixed',js(f'{co}/MODEL_STARTED.json')['config_sha256']==sha(W/'inputs/RUN_CONFIG.json'))
 ck(co+' prepared_input_hash',sha(W/co/'INPUT_READY.rds')==rec['input_ready_sha256'])
 design=read(f'{co}/design_matrix.csv').iloc[:,1:].to_numpy(float)
 ck(co+' design_rank_df',np.linalg.matrix_rank(design)==design.shape[1]==rec['rank'] and design.shape[0]-rec['rank']==rec['df']>=5)
 off=read(f'{co}/offset_identity.csv');ck(co+' offset_exact',np.array_equal(off.original_log_offset,off.depth_log_offset))
 lib=read(f'{co}/library_depth.csv');lib['cohort']=co;librows.append(lib)
 ck(co+' D_centered',np.allclose(lib.groupby('patient_unit').depth_log2_medianUMI.sum(),0,atol=1e-12))
 ck(co+' D_formula',np.allclose(lib.depth_log2_medianUMI,np.log2(lib.median_cell_UMI)-np.log2(lib.median_cell_UMI).groupby(lib.patient_unit).transform('mean'),atol=1e-12))
 ck(co+' cell_counts',lib.loc[lib.arm=='candidate','n_cells'].sum()==s['AB'] and lib.loc[lib.arm=='reference','n_cells'].sum()==s['CU'])
 rank=read(f'{co}/FULL_NONDEFINITION_RANK.csv');old=pd.read_csv(R/s['rank_path']);full=read(f'{co}/ALL_FIT_GENE_EFFECTS.csv')
 ck(co+' rank_universe',len(rank)==s['full_nondefinition_rank_n'] and set(rank.feature_id)==set(old.feature_id) and rank.symbol.is_unique and not rank.definition_related.any())
 ck(co+' full_fit_universe',len(full)==s['existing_fit_features'] and set(rank.feature_id)==set(full.loc[~full.definition_related,'feature_id']))
 ck(co+' finite_statistics',np.isfinite(full[['logFC','logCPM','F','PValue']]).all().all() and full.PValue.between(0,1).all())
 ck(co+' full_sort',rank.logFC.is_monotonic_decreasing)
 ck(co+' no_gene_BH',not any(x.lower().startswith(('q_','fdr','padj')) for x in full.columns))
 d=read(f'{co}/SIX_SET_RESULTS.csv');ck(co+' six_planned',len(d)==6 and set(d.pathway)==set(sets) and (d.BH_family_planned_n==6).all())
 valid=d.pval.notna();p=d.loc[valid,'pval'].to_numpy();order=np.argsort(p);q=np.empty(len(p));q[order]=np.minimum(1,np.minimum.accumulate((6*p[order]/np.arange(1,len(p)+1))[::-1])[::-1])
 ck(co+' BH_independent_arithmetic',np.allclose(q,d.loc[valid,'q_BH_sensitivity'],rtol=1e-12,atol=1e-14) and d.loc[~valid,'q_BH_sensitivity'].isna().all())
 for a in d.itertuples():
  cov=set(rank.symbol)&set(sets[a.pathway]);le=set(str(a.leading_edge).split(';')) if pd.notna(a.leading_edge) else set()
  ck(co+' coverage '+a.pathway,len(cov)==a.covered_n and len(sets[a.pathway])==a.defined_n)
  ck(co+' LE '+a.pathway,le<=cov)
  ck(co+' eligibility '+a.pathway,bool(a.eligible)==(5<=len(cov)<=500) and bool(a.eligible)==pd.notna(a.pval))
 d['cohort']=co;d['q_scope']='WITHIN_COHORT_6_PLANNED_INCLUDING_NA_NOT_GLOBAL';rows.append(d)
 diags.append({**{k:rec[k] for k in ['cohort','rank','df','fit_features','test_features','condition_number','depth_group_correlation','top_proportion','origin','TMM_reconstruction_max_abs_diff']},'pairs':s['pairs'],'AB':s['AB'],'CU':s['CU'],'background':s['background']})
depth=pd.concat(rows,ignore_index=True);csv(depth,'ALL24_DEPTH_SIX_SET_RESULTS.csv');csv(pd.DataFrame(diags),'DESIGN_DIAGNOSTICS.csv');csv(pd.concat(librows),'ALL_LIBRARY_DEPTH.csv')
ck('24_planned_22_tested',len(depth)==24 and depth.pval.notna().sum()==22)
base=pd.read_csv(R/'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/tables/ALL24_SIX_SET_RESULTS.csv');base['cohort']=base.analysis_id.replace({'GSE253903_ABref_C1':'GSE253903'})
cols=['cohort','pathway','defined_n','covered_n','NES','pval','q_BH_sensitivity','leading_edge']
comparison=base[cols].merge(depth[cols],on=['cohort','pathway'],suffixes=('_baseline','_depth'),validate='one_to_one')
ck('comparison_same_coverage',(comparison.covered_n_baseline==comparison.covered_n_depth).all());csv(comparison,'BASELINE_VS_DEPTH_ALL24.csv')
fas=read('adt/FAS_EXACT_UNION.csv');targets=read('inputs/ADT_TARGET_UNION.csv');members=read('inputs/ADT_FORMAL_MEMBERSHIPS.csv');receipt=js('adt/COMPLETE.json')
ck('ADT_exit_complete',js('adt/exit.json')['exit']==0 and receipt['status']=='COMPLETE')
ck('ADT_export_sha',sha(W/'adt/FAS_EXACT_UNION.csv')==receipt['result_sha256'])
ck('ADT_source_unchanged',receipt['source_sha256_before']==receipt['source_sha256_after']==cfg['ADT_source_sha256'])
ck('ADT_exact_union',len(fas)==1697 and fas.cell_key.is_unique and set(fas.cell_key)==set(targets.cell_key))
z=targets.merge(fas,on='cell_key',validate='one_to_one',suffixes=('_target','_export'))
for col in ['patient_unit','arm','source_cell_key','sampleID']: ck('ADT_exact_'+col,(z[col+'_target']==z[col+'_export']).all())
ck('ADT_full_denominator',receipt['CLR_denominator_features']==270 and np.allclose(z.CLR_denominator,z.original_fullprotein_denominator,atol=1e-10,rtol=0))
ck('ADT_integer_raw',np.isfinite(fas.FAS_raw).all() and (fas.FAS_raw>=0).all() and (fas.FAS_raw%1==0).all())
ck('ADT_CLR_formula',np.allclose(fas.FAS_CLR,np.log1p(fas.FAS_raw/fas.original_fullprotein_denominator),atol=1e-12,rtol=0))
m=members.merge(fas,on=['cell_key','patient_unit','arm'],validate='many_to_one')
ck('ADT_memberships',len(m)==1745 and not m[['background','cell_key']].duplicated().any())
summ=[]
for (bg,pat,arm),g in m.groupby(['background','patient_unit','arm'],sort=True):
 row=dict(background=bg,patient_unit=pat,arm=arm,n_cells=len(g))
 for col in ['FAS_raw','FAS_CLR']:
  for lab,quant in [('q25',.25),('median',.5),('q75',.75)]: row[col+'_'+lab]=g[col].quantile(quant)
 row['raw_nonzero_fraction']=float((g.FAS_raw>0).mean());summ.append(row)
arms=pd.DataFrame(summ);pairs=arms[arms.arm=='candidate'].drop(columns='arm').merge(arms[arms.arm=='reference'].drop(columns='arm'),on=['background','patient_unit'],suffixes=('_AB','_CU'),validate='one_to_one')
for col in ['FAS_raw_median','FAS_CLR_median','raw_nonzero_fraction']: pairs[col+'_delta_AB_minus_CU']=pairs[col+'_AB']-pairs[col+'_CU']
ck('ADT_pair_counts',pairs.groupby('background').size().to_dict()=={'PROTEIN_TR_TCM':8,'RNA_P16':16})
for bg,a,b in [('RNA_P16',903,399),('PROTEIN_TR_TCM',98,345)]:
 g=pairs[pairs.background==bg];ck('ADT_arm_counts '+bg,g.n_cells_AB.sum()==a and g.n_cells_CU.sum()==b)
agg=[]
for bg,g in pairs.groupby('background'):
 d=g.FAS_CLR_median_delta_AB_minus_CU
 agg.append(dict(background=bg,pairs=len(g),AB_cells=g.n_cells_AB.sum(),CU_cells=g.n_cells_CU.sum(),median_patient_delta_CLR=d.median(),q25_patient_delta_CLR=d.quantile(.25),q75_patient_delta_CLR=d.quantile(.75),negative_delta_pairs=(d<0).sum(),positive_delta_pairs=(d>0).sum(),zero_delta_pairs=(d==0).sum(),median_patient_delta_raw=g.FAS_raw_median_delta_AB_minus_CU.median()))
agg=pd.DataFrame(agg)
csv(m,'FAS_FORMAL_MEMBERSHIPS.csv');csv(arms,'FAS_PATIENT_ARM_DESCRIPTION.csv');csv(pairs,'FAS_PATIENT_PAIRED_DELTAS.csv');csv(agg,'FAS_BACKGROUND_DESCRIPTION.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none'})
cos=[s['cohort'] for s in spec];paths=list(sets);labels=['IFN-gamma (200)','IFN-alpha (97)','Shared (73)','Gamma-only (127)','Alpha-only (24)','Gamma minus Cai cytotoxic (196)']
fig,ax=plt.subplots(figsize=(10.5,6.1));val=depth.pivot(index='pathway',columns='cohort',values='NES').reindex(index=paths,columns=cos)
cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#eeeeee');im=ax.imshow(val,vmin=-2,vmax=2,cmap=cmap,aspect='auto');ax.set_xticks(range(4),[x.replace('GSE','')+f'\n{s["pairs"]} patient pairs' for x,s in zip(cos,spec)]);ax.set_yticks(range(6),labels)
for i,pth in enumerate(paths):
 for j,co in enumerate(cos):
  r=depth[(depth.cohort==co)&(depth.pathway==pth)].iloc[0]
  txt=f'NES {r.NES:+.2f}\nq {r.q_BH_sensitivity:.3f}'+(' *' if r.q_BH_sensitivity<.05 else '') if pd.notna(r.NES) else f'NA: {r.covered_n} covered'
  ax.text(j,i,txt,ha='center',va='center',color='white' if abs(r.NES)>1.45 else '#111111',fontsize=9)
ax.set_title('Same frozen cells, one added depth covariate\nAB minus C+U; full nondefinition logFC ranks',pad=14);fig.colorbar(im,ax=ax,label='NES',shrink=.8)
fig.text(.02,.025,'Source: four frozen RNA cohorts | paired edgeR 4.8.2; fgsea 1.36.2, 10,000 permutations\nBH: six planned tests per cohort, including NA; * q < 0.05. No global four-cohort FDR. STATE_DEPTH_01_v1',fontsize=8)
fig.tight_layout(rect=(0,.1,1,1));fig.savefig(W/'figures/DEPTH_SIX_SETS.png',dpi=180);fig.savefig(W/'figures/DEPTH_SIX_SETS.svg');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(10,5),sharey=True)
for ax,bg,title in zip(axs,['RNA_P16','PROTEIN_TR_TCM'],['RNA P16: 16 patient pairs','Protein TR_Tcm: 8 patient pairs']):
 g=pairs[pairs.background==bg]
 for r in g.itertuples(): ax.plot([0,1],[r.FAS_CLR_median_CU,r.FAS_CLR_median_AB],'-o',color='#527487',alpha=.65,lw=1,ms=4)
 ax.set_xticks([0,1],['C+U','AB']);ax.set_title(title);ax.set_xlim(-.2,1.2);ax.spines[['top','right']].set_visible(False)
axs[0].set_ylabel('Patient-arm median CD95 CLR');fig.suptitle('CD95 continuous measurements in frozen GSE314596 backgrounds')
fig.text(.04,.025,'Source: FAS.1 exact union, 1,697 cells; 48 cells shared between backgrounds. Each line = one patient.\nOriginal 270-protein CLR denominator; descriptive only, no test or positivity gate. STATE_DEPTH_01_v1',fontsize=8)
fig.tight_layout(rect=(0,.13,1,.94));fig.savefig(W/'figures/FAS_PATIENT_PAIRS.png',dpi=180);fig.savefig(W/'figures/FAS_PATIENT_PAIRS.svg');plt.close(fig)
csv(pd.DataFrame(checks),'QA_CHECKS.csv');put('receipts/NUMERICAL_QA.json',dict(status='PASS',checks=len(checks),protected_source_files=len(js('inputs/PROTECTED_HASHES.json')),time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Same executor independent arithmetic and identity checks; not external audit',real_DE=4,real_GSEA=4,ADT_export=1,new_gene_BH=0))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print(agg.to_string(index=False));print(depth[depth.pathway=='gamma_full'][['cohort','NES','pval','q_BH_sensitivity']].to_string(index=False));print('QA PASS',len(checks))
